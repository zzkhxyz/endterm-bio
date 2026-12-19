"""Verify committed fit exports remain usable by analysis and web."""

import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]


def test_results_are_source_aligned_and_shared_with_web() -> None:
    """The future site must read the same complete numerical result as analysis."""
    analysis_bytes = (ROOT / "analysis/outputs/results.json").read_bytes()
    web_bytes = (ROOT / "web/public/data/results.json").read_bytes()
    assert analysis_bytes == web_bytes
    result = json.loads(analysis_bytes)
    selection = json.loads((ROOT / "analysis/data/processed/selection.json").read_text())
    assert len(result["trajectories"]) == selection["selected_measurements"]
    assert result["metrics"]["n_observations"] == selection["selected_measurements"]
    assert result["bootstrap_uncertainty"]["completed_replicates"] >= 200
    assert {"e_A", "e_B", "psi"} <= set(result["profile_likelihood"])


def test_tagged_fits():
    for tag in ("brca10", "brca29", "gc23"):
        result = json.loads((ROOT / f"web/public/data/cohorts/{tag}.json").read_text())
        json.dumps(result, allow_nan=False)
        assert result["provenance"]["cohort_tag"] == tag
        assert set(result["joint_growth_comparison"]) == {"gompertz", "logistic", "exponential"}
        for row in result["joint_growth_comparison"].values():
            assert row["metrics"]["n_parameters_full"] == len(row["parameters"])
            assert row["metrics"]["lrt_mle_sigma_p"] <= 1
            assert row["effects"]["E_AB"] <= 1
            assert len(row["starts"]) == 5 and all(s["success"] for s in row["starts"])
            assert row["null_fit"]["success"]
            assert row["metrics"]["sse_log"] <= row["metrics"]["null_sse_log"]
        assert result["growth_model"] == min(
            result["control_growth_comparison"],
            key=lambda law: result["control_growth_comparison"][law]["aicc"],
        )
        assert result["joint_winner"] == min(
            result["joint_growth_comparison"],
            key=lambda law: result["joint_growth_comparison"][law]["metrics"]["full_aicc_mle"],
        )
        assert not result["identifiability_diagnostics"]["unclipped"]["clip_combo"]
        assert {
            "git_commit",
            "source_sha256",
            "seed",
            "timestamp_utc",
            "python_version",
            "package_versions",
            "wall_time_sec",
        } <= result["provenance"].keys()


def test_audit_macros():
    from pdxmodel.publication import TAGS, compare_row, render_macros

    def load(tag):
        return json.loads((ROOT / f"web/public/data/cohorts/{tag}.json").read_text(encoding="utf8"))

    results = {tag: load(tag) for tag in TAGS}
    rows = [compare_row(tag, result) for tag, result in results.items()]
    expected = render_macros(results, rows, [load("brca37"), load("gc25")])
    assert (ROOT / "report/results_macros.tex").read_text(encoding="utf8") == expected
