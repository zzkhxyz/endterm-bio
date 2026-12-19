from types import SimpleNamespace
from dataclasses import replace
import numpy as np
from test_model import fixture_cohort
from pdxmodel.config import CONFIG
from pdxmodel.model import solve_cohort
from pdxmodel import uncertainty


def test_deterministic_pool():
    c = fixture_cohort()
    x = np.array([0.04, 3.0, 0.2, 0.1, 2.0])
    y = solve_cohort(x, c, "logistic")
    fit = SimpleNamespace(growth="logistic", parameters=x, predicted=y)
    cfg = replace(CONFIG, bootstrap_replicates=3)
    c = replace(c, observed=y)
    a = uncertainty.block_wild_bootstrap(fit, c, cfg, workers=1)
    b = uncertainty.block_wild_bootstrap(fit, c, cfg, workers=2)
    assert a["psi_replicates"] == b["psi_replicates"]


def test_shared():
    from pdxmodel.diagnostics import expand

    assert np.array_equal(
        expand(np.array([0.1, 0.2, 4.0, 0.3, 0.4, 2]), 2, None), [0.1, 0.2, 4.0, 4.0, 0.3, 0.4, 2]
    )


def test_simulated_null_trial():
    from pdxmodel.simulation import simulate_one

    x = np.array([0.04, 3.0, 0.2, 0.1, 2.0])
    trial = (fixture_cohort(), x, CONFIG.sigma_log, (2, 3, 0.0))
    result = simulate_one((trial, np.random.SeedSequence(CONFIG.seed)))
    assert result is not None
    assert set(result) == {"fixed", "mle", "f", "empirical"}
    assert all(0 <= p <= 1 for p in result.values())


def test_power_grid():
    from pdxmodel.simulation import grid

    cells = grid(4.18)
    assert len(cells) == 60
    assert len([x for x in cells if x[-1] == 0]) == 12


def test_inference_artifacts():
    from pdxmodel.validation import OUT
    import json

    for tag in ("brca29", "brca10", "gc23"):
        result = json.loads((OUT / f"{tag}.json").read_text())
        boot = result["bootstrap_uncertainty"]
        assert boot["benchmark"]["n"] == 5
        assert (
            boot["completed_replicates"] + boot["nonconverged_or_failed"]
            == CONFIG.bootstrap_replicates
        )
        np.testing.assert_allclose(
            np.quantile(boot["psi_replicates"], [0.025, 0.975]), boot["ci95"]["psi"]
        )
        assert len(result["residual_diagnostics"]["trajectories"]) == 4 * result["n_lines"]
        info = result["identifiability_diagnostics"]
        assert set(info["structures"]) == {"free_K", "shared_K", "fixed_K", "exponential"}
        assert len(info["profiles"]) >= 7
        assert result["jacobian_uncertainty"]["condition_jtj"] >= 1
        if tag == "brca29":
            power = result["power_analysis"]
            assert len(power["rows"]) == 60
            assert power["benchmark"]["n"] == 5
            for row in power["rows"]:
                assert 0 < row["completed"] <= power["requested_per_cell"]
                for method, ci in row["ci95"].items():
                    assert -1e-10 <= ci[0] <= row[method] + 1e-10
                    assert row[method] <= ci[1] + 1e-10 <= 1.000001
