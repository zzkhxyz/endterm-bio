"""Resume tagged analysis in the documented order. Use --refit to invalidate fits."""

import argparse
import json
from dataclasses import asdict
from hashlib import sha256
from pdxmodel.checkpoint import export_fit
from pdxmodel.config import CONFIG
from pdxmodel.data import CSV_PATH, SOURCE_SHA256
from pdxmodel.validation import OUT, run_section
from pdxmodel.publication import TAGS

SECTIONS = {
    "sweep": "dose_sweep",
    "baselines": "baseline_comparison",
    "assumptions": "fixed_assumption_sensitivity",
    "lolo": "lolo_influence",
    "cv": "cv_metrics",
    "diagnostics": "residual_diagnostics",
    "bootstrap": "bootstrap_uncertainty",
    "power": "power_analysis",
}


def current(tag, r, starts):
    raw = (CSV_PATH.parent / tag / CSV_PATH.name).read_bytes().replace(b"\r\n", b"\n")
    digests = {sha256(v).hexdigest() for v in (raw, raw.replace(b"\n", b"\r\n"))}
    cfg = json.loads(json.dumps(asdict(CONFIG)))
    return (
        r.get("processed_sha256") in digests
        and r["provenance"]["source_sha256"] == SOURCE_SHA256
        and r["provenance"]["cohort_tag"] == tag
        and all(cfg.get(k) == v for k, v in r["fixed_assumptions"].items())
        and all(len(fit["starts"]) == starts for fit in r["joint_growth_comparison"].values())
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--multistart", type=int, default=5)
    parser.add_argument("--refit", action="store_true")
    parser.add_argument("--fit-only", action="store_true")
    parser.add_argument("--cohort", choices=[*TAGS, "gc25", "brca37"])
    args = parser.parse_args()
    if args.workers < 1 or args.multistart < 1:
        parser.error("workers and multistart must be positive")
    for tag in [args.cohort] if args.cohort else ["brca10", "brca29", "gc23", "brca37", "gc25"]:
        file = OUT / f"{tag}.json"
        r = json.loads(file.read_text(encoding="utf8")) if file.exists() else None
        if args.refit or not r or not current(tag, r, args.multistart):
            export_fit(tag, args.multistart)
            r = json.loads(file.read_text(encoding="utf8"))
        if args.fit_only or tag not in TAGS:
            continue
        for section, key in SECTIONS.items():
            if section == "power" and tag != "brca29":
                continue
            if key not in r:
                run_section(tag, section, args.workers)
        print(tag, "ready", flush=True)


if __name__ == "__main__":
    main()
