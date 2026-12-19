import numpy as np
import pandas as pd
from dataclasses import replace
from pdxmodel import fit, data, model
from pdxmodel.config import CONFIG
from test_model import fixture_cohort


def test_clipping():
    assert model.treatment_effects(0.6, 0.7, 50)[3] == 1
    assert model.treatment_effects(0.6, 0.7, 50, replace(CONFIG, clip_combo=False))[3] > 1


def test_growth():
    c = fixture_cohort()
    for law in ("logistic", "gompertz", "exponential"):
        x = [0.04] + ([] if law == "exponential" else [3]) + [0.2, 0.1, 2]
        y = model.solve_cohort(np.array(x), c, law)
        expected = model.control_prediction(c.days[:6], 200, 0.04, 3000, law)
        np.testing.assert_allclose(y[:6], expected, rtol=1e-5)
        assert len(model.parameter_names(c.lines, law)) == len(x)


def test_noise():
    a = fit.nested_tests(10, 12, 100, 4, CONFIG)
    b = fit.nested_tests(40, 48, 100, 4, CONFIG)
    assert np.isclose(a["lrt_mle_sigma"], 100 * np.log(1.2))
    assert np.isclose(a["f_test"], 19.2)
    assert a["lrt_mle_sigma_p"] == b["lrt_mle_sigma_p"]
    assert a["lrt_fixed_sigma_p"] != b["lrt_fixed_sigma_p"]


def test_funnel():
    df = fixture_cohort().frame.astype({"treatment": str, "pdx_id": str})
    df.treatment = df.treatment.replace({"control": "untreated", "A+B": "A + B"})
    bad = pd.concat([df, df.iloc[:1]]).assign(pdx_id="X-3077")
    _, meta = data.prepare_data(pd.concat([df, bad]), "BRCA", None, "A + B")
    assert meta["funnel"]["series_removed"]["duplicate_day"] == 1
    assert meta["highlight_lines"]["X-3077"]["status"] == "duplicate_day"
    assert (
        data.biomarker_counts(pd.DataFrame(columns=["gene", "category", "pdx_id"]), ["X"])["PTEN"][
            "n_missing"
        ]
        == 1
    )


def test_grouped_derivatives():
    df = fixture_cohort().frame
    c = model.Cohort.from_frame(pd.concat([df, df.assign(pdx_id="second")]))
    x = np.array([0.04, 0.07, 3.0, 5.0, 0.2, 0.1, 2.0])
    jac = fit.grouped_jacobian(x, c, "logistic", CONFIG)
    direct = np.column_stack(
        [
            (fit.residuals(x + eps, c, "logistic") - fit.residuals(x - eps, c, "logistic")) / 2e-5
            for eps in np.eye(len(x)) * 1e-5
        ]
    )
    np.testing.assert_allclose(jac, direct, rtol=0.001, atol=0.001)


def test_reference_still_matches_solver():
    import json
    from pdxmodel.parity import TARGET, cases

    stored = json.loads(TARGET.read_text())
    for case, ref in zip(cases(), stored["cases"], strict=True):
        np.testing.assert_allclose(case.pop("expected"), ref.pop("expected"), rtol=1e-5)
        assert json.loads(json.dumps(case)) == ref


def test_failed_inference(monkeypatch):
    from types import SimpleNamespace
    import pytest

    c = fixture_cohort()
    x = np.array([0.04, 3.0, 0.2, 0.1, 2.0])
    failed = SimpleNamespace(success=False, status=0, fun=np.ones(24), jac=np.zeros((24, 5)), x=x)
    monkeypatch.setattr(fit, "least_squares", lambda *a, **k: failed)
    with pytest.raises(RuntimeError):
        fit.fit_joint(c, "logistic", x[:2], warm=x)
    with pytest.raises(RuntimeError):
        fit.fit_bliss_null(c, "logistic", x)


def test_reversed_nested_models():
    import pytest

    with pytest.raises(ValueError):
        fit.nested_tests(12, 10, 100, 4)


def test_exponential_diagnostics():
    from types import SimpleNamespace
    from pdxmodel.uncertainty import jacobian_diagnostics
    from pdxmodel.sensitivity import local_sensitivity

    c = fixture_cohort()
    f = SimpleNamespace(
        parameters=np.array([0.04, 0.2, 0.1, 2.0]),
        residuals=np.ones(24),
        jacobian=np.eye(24, 4),
        growth="exponential",
    )
    assert len(jacobian_diagnostics(f, c)["ci95"]) == 4
    assert len(local_sensitivity(f, c)) == 4


def test_summary_clip():
    from pdxmodel.export import add_summary

    result = {
        "parameters": {"e_A": 0.6, "e_B": 0.7, "psi": 50},
        "metrics": {"lrt_p_value": 0.5},
        "trajectories": [{"weighted_log_residual": 1.0}],
    }
    add_summary(result)
    assert result["summary"]["fitted_combo_effect"] == 1
