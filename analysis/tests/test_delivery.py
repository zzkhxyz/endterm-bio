import json
from pathlib import Path
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[2]


def test_summary():
    base = ROOT / "web/public/data"
    path = base / "results_summary.json"
    summary = json.loads(path.read_text())
    assert path.stat().st_size < 16000
    assert "trajectories" not in summary
    for row in summary["comparison"]:
        tag = row["tag"]
        result = json.loads((base / "cohorts" / f"{tag}.json").read_text())
        assert row["psi"] == result["effects"]["psi"]
        assert len(result["trajectories"]) == result["metrics"]["n_observations"]
        assert (
            row["alpha_mle"]
            == result["dose_sweep"]["logistic"]["tipping_points"]["lrt_mle_sigma_p"]
        )
        assert row["n"] == result["n_lines"]
        assert (ROOT / f"analysis/outputs/cohorts/{tag}.json").read_bytes() == (
            base / f"cohorts/{tag}.json"
        ).read_bytes()


def test_packaged_sources():
    from pdxmodel.deliverables import submission_files

    names = {p.relative_to(ROOT).as_posix() for p in submission_files()}
    assert {
        "web/public/report.pdf",
        "report/references.bib",
        "report/results_macros.tex",
        "analysis/src/pdxmodel/simulation.py",
    } <= names
    assert not any("superpowers" in s or s.endswith((".zip", ".xlsx")) for s in names)
    assert not any("nirs_submission" in s or s.endswith(".docx") or "nirs_meta" in s for s in names)
    if (ROOT / "submission.zip").exists():
        with ZipFile(ROOT / "submission.zip") as z:
            assert set(z.namelist()) == names and z.testzip() is None
