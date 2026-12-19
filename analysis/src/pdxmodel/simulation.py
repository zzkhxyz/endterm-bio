"""Conditional design simulations with empirical schedules and nuisance refits."""

from dataclasses import replace
from itertools import product
from collections import defaultdict
from time import perf_counter
import json

import numpy as np
from scipy.stats import wilcoxon, binomtest

from pdxmodel.config import CONFIG
from pdxmodel.data import ANALYSIS_ROOT
from pdxmodel.fit import nested_tests
from pdxmodel.model import solve_cohort
from pdxmodel.validation import vector, refit


def grid(psi):
    return list(product(CONFIG.power_lines, CONFIG.power_mice, (*CONFIG.power_psi, psi)))


def simulate_one(arg):
    import gc

    gc.collect()
    (source, theta, sigma, cell), seed = arg
    rng = np.random.default_rng(seed)
    m, n, truth = cell
    take = rng.integers(source.n_lines, size=m)
    arms = (take[:, None] * 4 + np.arange(4)).ravel()
    indices = [np.flatnonzero(source.obs_series_index == k) for k in arms]
    ix = np.concatenate(indices)
    days = source.days[ix]
    series = np.repeat(np.arange(4 * m), list(map(len, indices)))
    # Reindex observed schedules directly. No synthetic calendar or extrapolation.
    c = replace(
        source,
        lines=tuple(map(str, range(m))),
        frame=source.frame.iloc[ix]
        .reset_index(drop=True)
        .assign(pdx_id=np.repeat(np.arange(m).astype(str), 4)[series]),
        observed=source.observed[ix],
        days=days,
        obs_series_index=series,
        obs_time_index=source.obs_time_index[ix],
        line_index=np.arange(4 * m) // 4,
        arm_index=np.arange(4 * m) % 4,
        initial_volume=source.initial_volume[arms],
    )
    x = np.r_[theta[take], theta[source.n_lines + take], theta[-3:-1], truth]
    mu = np.log(solve_cohort(x, c, "logistic"))
    eps = rng.normal(0, sigma, (n, len(mu)))
    eps[:, days == 0] = 0
    mean = eps.mean(axis=0)
    # Identical calendar per mouse: sum SSE = n*SSE(mean log volume) + within SSE.
    within = float(np.sum((eps - mean) ** 2))
    y = mu + mean
    try:
        _, _, stats, _ = refit(replace(c, observed=np.exp(y)), "logistic", x)
        met = nested_tests(
            stats["sse_log"] * n + within, stats["null_sse_log"] * n + within, len(y) * n, len(x)
        )
    except (ValueError, RuntimeError):
        return None
    split = np.cumsum(list(map(len, indices)))[:-1]
    ts = np.split(days, split)
    logs = np.split(y, split)
    excess = []
    for i in range(0, len(ts), 4):
        end = min(t[-1] for t in ts[i : i + 4])
        control, a, b, ab = [
            np.interp(end, t, v) - v[0] for t, v in zip(ts[i : i + 4], logs[i : i + 4], strict=True)
        ]
        excess.append(a + b - control - ab)
    return dict(
        fixed=float(met["lrt_fixed_sigma_p"]),
        mle=float(met["lrt_mle_sigma_p"]),
        f=float(met["f_test_p"]),
        empirical=float(wilcoxon(excess).pvalue),
    )


def power(c, result, workers):
    """BRCA-29 reference case. Cache individual simulations outside the distributable archive."""
    from pdxmodel.validation import recycled
    from hashlib import sha256
    from dataclasses import asdict
    from pathlib import Path

    theta = vector(c, result, "logistic")
    sigma = result["joint_growth_comparison"]["logistic"]["metrics"]["sigma_mle"]
    cells = grid(theta[-1])
    repetitions = CONFIG.power_replicates
    schedule = [cell for j in range(repetitions) for cell in cells]
    # Spread pilot across M, n and truth while preserving deterministic task IDs.
    seed = np.random.SeedSequence(CONFIG.seed)
    children = seed.spawn(len(schedule))
    digest = sha256(
        json.dumps([result["processed_sha256"], theta.tolist(), sigma, asdict(CONFIG)]).encode()
    )
    for module in ("simulation", "model", "fit", "validation"):
        digest.update(Path(__file__).with_name(module + ".py").read_bytes())
    root = ANALYSIS_ROOT.parent / "work" / ("power-" + digest.hexdigest()[:16])
    root.mkdir(parents=True, exist_ok=True)
    cache = root / "replicates.txt"
    finished = {}
    if cache.exists():
        for line in cache.read_text().splitlines():
            k, v = json.loads(line)
            finished[k] = v
    pilot = [0, 16, 32, 48, 59]
    order = pilot + [k for k in range(len(schedule)) if k not in pilot]

    def args(ids):
        return [((c, theta, sigma, schedule[k]), children[k]) for k in ids]

    with cache.open("a") as stream:

        def run(ids):
            for k, v in zip(ids, recycled(simulate_one, args(ids), workers), strict=True):
                finished[k] = v
                print(json.dumps([k, v]), file=stream, flush=True)
                if len(finished) % 100 == 0:
                    print("Power", len(finished), "/", len(schedule), flush=True)

        start = perf_counter()
        run(pilot)
        seconds = perf_counter() - start
        bench = dict(
            n=5, seconds=seconds, estimated_total_sec=seconds * len(schedule) / 5, workers=workers
        )
        print("Power pilot", bench, flush=True)
        if not any(finished[k] for k in pilot):
            raise RuntimeError("No converged pilots")
        run([k for k in order if k not in finished])
    by_cell = defaultdict(list)
    for k, cell in enumerate(schedule):
        if finished[k] is not None:
            by_cell[cell].append(finished[k])
    rows = []
    for cell in cells:
        values = by_cell[cell]
        if not values:
            raise RuntimeError("No valid fit for cell")
        row = dict(M=cell[0], n=cell[1], psi_true=cell[2], completed=len(values), ci95={})
        for method in values[0]:
            count = sum(v[method] < CONFIG.alpha_level for v in values)
            row[method] = count / len(values)
            row["ci95"][method] = list(binomtest(count, len(values)).proportion_ci(method="wilson"))
        rows.append(row)
    return dict(
        benchmark=bench,
        rows=rows,
        requested_per_cell=repetitions,
        level=CONFIG.alpha_level,
        sigma=sigma,
        model="Logistic, BRCA-29 empirical r/K and schedules, Gaussian log errors after day zero. Conditional on observed dropout. Full nonlinear refits starting at generating values. Two-sided empirical Bliss at interpolated minimum last day. Wilson intervals.",
    )
