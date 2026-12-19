"""Run metadata for machine-readable artifacts."""

import platform
import subprocess
from datetime import datetime, timezone
from importlib.metadata import version
from pathlib import Path
from time import perf_counter

from pdxmodel.config import CONFIG


def provenance(tag, source, started):
    root = Path(__file__).resolve().parents[3]
    commit = subprocess.run(["git", "rev-parse", "HEAD"], cwd=root, capture_output=True, text=True)
    return dict(
        git_commit=commit.stdout.strip() or None,
        source_sha256=source,
        cohort_tag=tag,
        seed=CONFIG.seed,
        timestamp_utc=datetime.now(timezone.utc).isoformat(),
        python_version=platform.python_version(),
        package_versions={k: version(k) for k in ("numpy", "scipy", "pandas", "openpyxl")},
        wall_time_sec=perf_counter() - started,
    )
