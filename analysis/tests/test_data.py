"""Integrity checks for the committed, observed Part A cohort."""

import json
from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[1]


def test_processed_cohort_has_complete_quartets() -> None:
    """Every selected line must have four usable measured trajectories."""
    data = pd.read_csv(ROOT / "data/processed/pdx_combo.csv")
    metadata = json.loads((ROOT / "data/processed/selection.json").read_text(encoding="utf-8"))
    assert list(data.columns) == ["pdx_id", "cancer_type", "treatment", "day", "volume_mm3"]
    assert len(data) == metadata["selected_measurements"]
    assert set(data["pdx_id"]) == set(metadata["selected_pdx_ids"])
    assert set(data["cancer_type"]) == {metadata["cancer_type"]}
    assert set(data["treatment"]) == {"control", "A", "B", "A+B"}
    assert not data.isna().any().any()
    assert not data.duplicated(["pdx_id", "treatment", "day"]).any()
    assert (data["volume_mm3"] > 0).all()
    for _, series in data.groupby(["pdx_id", "treatment"]):
        assert len(series) >= 6
        assert series["day"].min() == 0


def test_tagged_cohorts():
    root = ROOT / "data/processed"
    for tag, size in (("brca10", 10), ("brca29", 29), ("gc23", 23), ("all52", 52)):
        df = pd.read_csv(root / tag / "pdx_combo.csv")
        meta = json.loads((root / tag / "selection.json").read_text())
        assert meta["selected_lines"] == size == df.pdx_id.nunique()
        assert (df.volume_mm3 > 0).all()
        assert not df.duplicated(["pdx_id", "treatment", "day"]).any()
        arms = df.groupby(["pdx_id", "treatment"]).day
        assert len(arms) == 4 * size and (arms.min() == 0).all() and (arms.size() >= 6).all()
        funnel = meta["funnel"]
        assert funnel["all_series"] == funnel["eligible_series"] + sum(
            funnel["series_removed"].values()
        )
        assert funnel["candidate_quartets"] == funnel["complete_quartets"] + sum(
            funnel["quartets_removed"].values()
        )
        for stats in meta["biomarkers"].values():
            assert stats["n_profiled"] + stats["n_missing"] == size
        if tag == "brca29":
            assert {k: v["status"] for k, v in meta["highlight_lines"].items()} == {
                "X-3077": "nonpositive_volume",
                "X-3078": "selected",
                "X-1828": "too_short",
            }
    pd.testing.assert_frame_equal(
        pd.read_csv(root / "pdx_combo.csv"), pd.read_csv(root / "brca10/pdx_combo.csv")
    )
