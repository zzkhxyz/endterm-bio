"""Offline synthetic LSODA reference for Node parity tests."""

import json
from dataclasses import replace, asdict
from hashlib import sha256
from pathlib import Path
from time import perf_counter

import pandas as pd
import numpy as np

from pdxmodel.config import CONFIG
from pdxmodel.model import ARM_ORDER, Cohort, solve_cohort
from pdxmodel.provenance import provenance

TARGET = Path(__file__).resolve().parents[3] / "web/scripts/parity.json"


def cases():
    frame = pd.DataFrame(
        [("x", "BRCA", arm, t, 200.0) for arm in ARM_ORDER for t in range(41)],
        columns=["pdx_id", "cancer_type", "treatment", "day", "volume_mm3"],
    )
    c = Cohort.from_frame(frame)
    rows = []
    for law in CONFIG.growth_laws:
        for psi, clip in [(2.0, True), (CONFIG.wide_interaction[1], True), (50.0, False)]:
            cfg = replace(CONFIG, clip_combo=clip)
            effects = dict(a=0.25, b=0.25, psi=psi)
            x = np.array([0.04] + ([] if law == "exponential" else [3.0]) + list(effects.values()))
            y = solve_cohort(x, c, law, cfg).reshape(4, -1)
            for arm, expected in zip(ARM_ORDER, y, strict=True):
                rows.append(
                    dict(
                        law=law,
                        arm=arm,
                        initial=200.0,
                        r=0.04,
                        capacity=3000.0,
                        fixed=asdict(cfg),
                        effects=effects,
                        expected=expected.tolist(),
                    )
                )
    return rows


if __name__ == "__main__":
    started = perf_counter()
    rows = cases()
    source = sha256(Path(__file__).read_bytes()).hexdigest()
    TARGET.write_text(
        json.dumps(
            dict(cases=rows, provenance=provenance("synthetic", source, started)), allow_nan=False
        )
        + "\n",
        encoding="utf-8",
    )
