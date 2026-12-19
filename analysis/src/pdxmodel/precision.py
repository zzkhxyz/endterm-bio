"""Extend only the BRCA null cell using the original round-major stream IDs."""

import json
from dataclasses import asdict
from hashlib import sha256
from pathlib import Path
from time import perf_counter

import numpy as np
from scipy.stats import binomtest

from pdxmodel.config import CONFIG
from pdxmodel.data import ANALYSIS_ROOT
from pdxmodel.simulation import grid, simulate_one
from pdxmodel.validation import inputs, recycled, vector


def extend(workers=4, target=200):
    start = perf_counter()
    c, r = inputs("brca29")
    theta = vector(c, r, "logistic")
    sigma = r["joint_growth_comparison"]["logistic"]["metrics"]["sigma_mle"]
    cells = grid(theta[-1])
    cell = (c.n_lines, 1, 0.0)
    ids = [cells.index(cell) + len(cells) * j for j in range(target)]
    digest = sha256(
        json.dumps([r["processed_sha256"], theta.tolist(), sigma, asdict(CONFIG)]).encode()
    )
    for module in ("simulation", "model", "fit", "validation"):
        digest.update(Path(__file__).with_name(module + ".py").read_bytes())
    root = ANALYSIS_ROOT.parent / "work" / ("power-" + digest.hexdigest()[:16])
    root.mkdir(parents=True, exist_ok=True)
    cache = root / "precision.txt"
    done = {}
    for path in [root / "replicates.txt", cache]:
        if path.exists():
            for line in path.read_text().splitlines():
                k, v = json.loads(line)
                if k in ids and v:
                    done[k] = v
    print(root, len(done), "cached", flush=True)
    grid_result = r["power_analysis"]
    base = next(x for x in grid_result["rows"] if (x["M"], x["n"], x["psi_true"]) == cell)
    methods = base["ci95"].keys()
    todo = [k for k in ids if k not in done]
    args = [
        ((c, theta, sigma, cell), np.random.SeedSequence(CONFIG.seed, spawn_key=(k,))) for k in todo
    ]
    with cache.open("a") as out:
        for k, v in zip(todo, recycled(simulate_one, args, workers), strict=True):
            if v is None:
                raise RuntimeError(f"fit failed at {k}")
            done[k] = v
            print(json.dumps([k, v]), file=out, flush=True)
            if len(done) % 20 == 0:
                print(len(done), round(perf_counter() - start), flush=True)
    row = dict(
        M=cell[0],
        n=1,
        psi_true=0,
        completed=target,
        ci95={},
        counts={},
        seed=CONFIG.seed,
        first_id=ids[0],
        stride=len(cells),
        includes_original=base["completed"],
    )
    for method in methods:
        flags = [done[k][method] < CONFIG.alpha_level for k in ids]
        n = base["completed"]
        if sum(flags[:n]) / n != base[method]:
            raise ValueError("Original rejection counts differ")
        count = sum(flags)
        row["counts"][method] = count
        row[method] = count / target
        row["ci95"][method] = list(binomtest(count, target).proportion_ci(method="wilson"))
    grid_result["fpr_high_precision"] = row
    from pdxmodel.provenance import provenance
    from pdxmodel.data import SOURCE_SHA256

    if todo or "fpr_high_precision" not in r["section_provenance"]:
        r["section_provenance"]["fpr_high_precision"] = provenance("brca29", SOURCE_SHA256, start)
    from pdxmodel.validation import OUT

    payload = json.dumps(r, allow_nan=False, separators=(",", ":")) + "\n"
    for folder in (OUT, ANALYSIS_ROOT / "outputs/cohorts"):
        (folder / "brca29.json").write_text(payload, encoding="utf8")
    print(row)


if __name__ == "__main__":
    extend()
