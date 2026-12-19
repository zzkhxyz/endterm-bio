import numpy as np

from pdxmodel import data


def test_zero_split():
    assert data.volume_flags([1, 0, -2]) == {"zero": True, "negative": True}


def test_crossings():
    from pdxmodel.validation import crossings

    assert np.allclose(crossings([0.4, 0.5, 0.6], [0, 0.1, 0], 0.05), [0.45, 0.55])
    assert crossings([0.4, 0.5, 0.6], [0, 0.05, 0.1], 0.05) == [0.5]


def test_indices():
    from pdxmodel.baselines import indices, recist

    row = indices({"control": 2, "A": 1, "B": 1, "A+B": -1})
    assert row == {"HSA": 2, "Bliss": 1}
    assert recist(np.array([0, 10, 20]), np.array([100, 1, 1]))["category"] == "CR"


def test_relaxed():
    import json

    for tag, n in [("brca37", 37), ("gc25", 25)]:
        meta = json.loads((data.CSV_PATH.parent / tag / "selection.json").read_text())
        assert meta["selected_lines"] == n
        assert meta["min_points"] == 4
        assert meta["data_quality_audit"]["nonpositive"]["global"]["series"] == 134


def test_sweep_profile_agreement():
    import json

    from pdxmodel.validation import OUT

    for tag in ("brca29", "gc23", "brca10"):
        result = json.loads((OUT / f"{tag}.json").read_text())
        for law in ("logistic", "gompertz"):
            rows = result["dose_sweep"][law]["rows"]
            assert len(rows) == 15
            for row in rows:
                assert (row["ci_low"] <= 0 <= row["ci_high"]) == (row["lrt_mle_sigma_p"] >= 0.05)


def test_validation_sections():
    import json

    from pdxmodel.validation import OUT

    for tag in ("brca10", "brca29", "gc23"):
        result = json.loads((OUT / f"{tag}.json").read_text())
        assert len(result["fixed_assumption_sensitivity"]) == 32
        n = result["n_lines"]
        held = [line for fold in result["cv_metrics"]["folds"] for line in fold["held"]]
        assert len(held) == len(set(held)) == n
        assert len(result["lolo_influence"]["rows"]) == n
        b = result["baseline_comparison"]
        assert b["interpolated"]["n"] == sum(b["mrecist"]["A+B"].values()) == n
        assert b["exact"]["n"] == sum(r["exact"] is not None for r in b["rows"])
        assert result["lolo_influence"]["benchmark"]["n"] == 5
        for law in ("logistic", "gompertz"):
            for roots in result["dose_sweep"][law]["tipping_points"].values():
                assert roots == sorted(set(roots)) and all(0.3 <= v <= 1.2 for v in roots)
        for row in result["dose_sweep"]["logistic"]["rows"]:
            assert np.isclose(row["delta_aicc_mle"], row["null_aicc_mle"] - row["full_aicc_mle"])
