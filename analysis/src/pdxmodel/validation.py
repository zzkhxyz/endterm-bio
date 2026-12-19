"""Independent tagged refits. Only validation splits discard the full-data starts."""

import json
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
from itertools import product
from time import perf_counter

import numpy as np
import pandas as pd
from scipy.optimize import least_squares
from scipy.stats import chi2, norm

from pdxmodel.config import CONFIG
from pdxmodel.data import ANALYSIS_ROOT, CSV_PATH, SOURCE_SHA256
from pdxmodel.fit import (
    fit_bliss_null,
    fit_controls,
    fit_joint,
    grouped_jacobian,
    nested_tests,
    residuals,
)
from pdxmodel.model import (
    Cohort,
    combo_a_effect,
    effect_diagnostics,
    parameter_bounds,
    parameter_names,
    solve_cohort,
)
from pdxmodel.provenance import provenance

OUT = ANALYSIS_ROOT.parent / "web/public/data/cohorts"


def inputs(tag):
    root = CSV_PATH.parent / tag
    c = Cohort.from_frame(pd.read_csv(root / CSV_PATH.name))
    result = json.loads((OUT / f"{tag}.json").read_text())
    return c, result


def save(tag, result, key, value, start):
    result[key] = value
    result.setdefault("section_provenance", {})[key] = provenance(tag, SOURCE_SHA256, start)
    path = OUT / f"{tag}.json"
    temp = path.with_suffix(".tmp")
    temp.write_text(
        json.dumps(result, allow_nan=False, separators=(",", ":")) + "\n", encoding="utf-8"
    )
    temp.replace(path)


def jobs(fn, items, workers, seed=CONFIG.seed):
    args = list(zip(items, np.random.SeedSequence(seed).spawn(len(items)), strict=True))
    if workers == 1:
        return [fn(arg) for arg in args]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        return list(pool.map(fn, args))


def vector(c, result, law):
    params = result["joint_growth_comparison"][law]["parameters"]
    return np.array([params[k] for k in parameter_names(c.lines, law)])


def crossings(xs, ys, level):
    out = []
    for i, (x, y) in enumerate(zip(xs, ys, strict=True)):
        if y == level:
            out.append(x)
        elif i and (ys[i - 1] - level) * (y - level) < 0:
            out.append(xs[i - 1] + (x - xs[i - 1]) * (level - ys[i - 1]) / (y - ys[i - 1]))
    return out


def refit(c, law, warm, cfg=CONFIG):
    x, r, j = fit_joint(c, law, None, cfg, warm=warm)
    null, r0 = fit_bliss_null(c, law, x, cfg)
    if r @ r > r0 @ r0:
        x, r, j = fit_joint(c, law, None, cfg, warm=null)
    m = nested_tests(r @ r * cfg.sigma_log**2, r0 @ r0 * cfg.sigma_log**2, len(r), len(x), cfg)
    return x, null, m, j


def profile(c, law, cfg, x, m, j, index=-1):
    """Connected profile interval by bracketing and interpolation, with nuisance refits."""
    n = len(c.observed)
    idx = index % len(x)
    lo, hi = parameter_bounds(c.n_lines, cfg, law)
    keep = np.arange(len(x)) != idx
    target = chi2.ppf(1 - cfg.alpha_level, 1)
    se = np.sqrt(max(0, np.linalg.pinv(j.T @ j)[idx, idx])) * m["sigma_unb"] / cfg.sigma_log
    half = norm.ppf(1 - cfg.alpha_level / 2) * se
    ends = []
    edge = []
    for bound in (lo[idx], hi[idx]):
        step = np.sign(bound - x[idx]) * max(half, abs(x[idx]) * 0.02, 0.001)
        z = x.copy()
        prev = x[idx]
        before = 0.0
        while prev != bound:
            v = float(np.clip(prev + step, lo[idx], hi[idx]))
            # Include the null as an exact knot, including when psi is on a bound.
            if idx == len(x) - 1 and prev * v < 0:
                v = 0.0
            z[idx] = v

            def fun(free):
                z[keep] = free
                return residuals(z, c, law, cfg)

            def jac(free):
                z[keep] = free
                return grouped_jacobian(z, c, law, cfg)[:, keep]

            opt = least_squares(fun, z[keep], jac=jac, bounds=(lo[keep], hi[keep]), x_scale="jac")
            if not opt.success:
                raise RuntimeError("Unconverged profile")
            z[keep] = opt.x
            val = n * np.log((opt.fun @ opt.fun) * cfg.sigma_log**2 / m["sse_log"])
            if val >= target:
                if idx == len(x) - 1 and (
                    x[idx] - lo[idx] < cfg.bound_tolerance or hi[idx] - x[idx] < cfg.bound_tolerance
                ):
                    from scipy.optimize import brentq

                    def score(point):
                        z[idx] = point
                        fit = least_squares(
                            fun, z[keep], jac=jac, bounds=(lo[keep], hi[keep]), x_scale="jac"
                        )
                        if not fit.success:
                            raise RuntimeError("Unconverged boundary profile")
                        return (
                            n * np.log((fit.fun @ fit.fun) * cfg.sigma_log**2 / m["sse_log"])
                            - target
                        )

                    prev = brentq(score, min(prev, v), max(prev, v), xtol=0.002)
                    break
                # Interpolate signed root LR, locally linear near optimum.
                a = np.sqrt(max(0, before))
                prev = prev + (v - prev) * (np.sqrt(target) - a) / (np.sqrt(val) - a)
                break
            prev, before = v, val
            step *= 1.6
        ends.append(prev)
        edge.append(bool(prev == bound))
    return dict(profile=ends, profile_at_bound=edge, wald=[x[idx] - half, x[idx] + half])


def sweep_job(arg):
    (c, law, warm, alpha), _ = arg
    cfg = replace(CONFIG, combo_a_dose_ratio=alpha)
    x0 = warm.copy()
    a, b, psi = x0[-3:]
    old = effect_diagnostics(a, b, psi)["E_AB"]
    ac = combo_a_effect(a, cfg)
    x0[-1] = (old - ac - b + ac * b) / (ac * b)
    x, _, m, j = refit(c, law, x0, cfg)
    effects = effect_diagnostics(*x[-3:], cfg)
    ci = profile(c, law, cfg, x, m, j)
    k = x[c.n_lines : -3]
    lower, upper = cfg.carrying_capacity_1000_bounds
    return dict(
        alpha=alpha,
        **effects,
        **m,
        **ci,
        psi_point=x[-1],
        max_E_AB=effects["E_AB"],
        ci_low=ci["profile"][0],
        ci_high=ci["profile"][1],
        rmse_log=m["sigma_mle"],
        k_lower_bound_count=int(sum(k <= lower + cfg.bound_tolerance)),
        k_upper_bound_count=int(sum(k >= upper - cfg.bound_tolerance)),
        converged=True,
    )


def sweep(tag, c, result, workers):
    for law in ("logistic", "gompertz"):
        cached = result.get("dose_sweep", {}).get(law, {})
        if cached.get("profile_version") == 2:
            continue
        t = perf_counter()
        valid = {
            r["alpha"]: r
            for r in cached.get("rows", [])
            if r["psi"] > 0 and r["ci_low"] > 0 and r["lrt_mle_sigma_p"] < CONFIG.alpha_level
        }
        fresh = jobs(
            sweep_job,
            [(c, law, vector(c, result, law), a) for a in CONFIG.alpha_grid if a not in valid],
            workers,
        )
        rows = sorted([*valid.values(), *fresh], key=lambda r: r["alpha"])
        tips = {
            k: crossings(list(CONFIG.alpha_grid), [r[k] for r in rows], level)
            for k, level in [
                ("lrt_fixed_sigma_p", CONFIG.alpha_level),
                ("lrt_mle_sigma_p", CONFIG.alpha_level),
                ("delta_aicc_mle", 0),
            ]
        }
        print(tag, law, tips, flush=True)
        if law == result["growth_model"]:
            eq = next(r for r in rows if r["alpha"] == 1)
            result["dose_assumption_sensitivity"] = dict(
                equal_dose_ratio=1,
                equal_dose_psi_point=eq["psi"],
                equal_dose_lrt_p_value=eq["lrt_mle_sigma_p"],
                equal_dose_delta_aic_bliss_minus_full=eq["lrt_mle_sigma"] - 2,
                equal_dose_delta_bic_bliss_minus_full=eq["delta_bic_mle"],
            )
        result.setdefault("dose_sweep", {})[law] = dict(
            profile_version=2,
            rows=rows,
            tipping_points=tips,
            provenance=provenance(tag, SOURCE_SHA256, t),
        )
        save(tag, result, "dose_sweep", result["dose_sweep"], t)


def lolo_job(arg):
    (c, law, params, line, base), _ = arg
    train = Cohort.from_frame(c.frame[c.frame.pdx_id != line].copy())
    x0 = np.array([params[k] for k in parameter_names(train.lines, law)])
    x, _, m, _ = refit(train, law, x0)
    return dict(
        line=line,
        psi=x[-1],
        delta_psi=x[-1] - params["psi"],
        delta_lrt_mle_p=m["lrt_mle_sigma_p"] - base["lrt_mle_sigma_p"],
        delta_aicc_mle=m["delta_aicc_mle"] - base["delta_aicc_mle"],
        p_mle=m["lrt_mle_sigma_p"],
        aicc_null_minus_full=m["delta_aicc_mle"],
    )


def lolo(tag, c, result, workers):
    t = perf_counter()
    tasks = [
        (c, result["growth_model"], result["parameters"], line, result["metrics"])
        for line in c.lines
    ]
    first = jobs(lolo_job, tasks[:5], workers)
    elapsed = perf_counter() - t
    bench = dict(
        n=5, seconds=elapsed, estimated_total_sec=elapsed * len(tasks) / 5, workers=workers
    )
    print(tag, "LOLO", bench, flush=True)
    rows = first + jobs(lolo_job, tasks[5:], workers)
    top = sorted(rows, key=lambda r: -abs(r["delta_psi"]))[:3]
    save(tag, result, "lolo_influence", dict(benchmark=bench, rows=rows, top3=top), t)


def assumption_job(arg):
    (c, law, x0, kind, options), _ = arg
    cfg = replace(CONFIG, **options)
    x, _, m, _ = refit(c, law, x0, cfg)
    return dict(
        kind=kind,
        options=options,
        **effect_diagnostics(*x[-3:], cfg),
        p_mle=m["lrt_mle_sigma_p"],
        rmse_log=m["sigma_mle"],
    )


def assumptions(tag, c, result, workers):
    t = perf_counter()
    law = result["growth_model"]
    warm = vector(c, result, law)
    tasks = [(c, law, warm, "oat", {key: v}) for key, grid in CONFIG.oat for v in grid]
    tasks.append((c, law, warm, "oat", {"sigma_log": result["metrics"]["sigma_mle"]}))
    grids = dict(CONFIG.oat[:-1])
    for vals in product(*[(g[0], g[-1]) for g in grids.values()]):
        tasks.append((c, law, warm, "corner", dict(zip(grids, vals, strict=True))))
    save(tag, result, "fixed_assumption_sensitivity", jobs(assumption_job, tasks, workers), t)


def run_section(tag, section, workers):
    c, result = inputs(tag)
    if section == "sweep":
        sweep(tag, c, result, workers)
    elif section == "lolo":
        lolo(tag, c, result, workers)
    elif section == "assumptions":
        assumptions(tag, c, result, workers)
    elif section == "cv":
        cv(tag, c, result, workers)
    elif section == "baselines":
        from pdxmodel.baselines import baselines

        start = perf_counter()
        effects = result["effects"]
        effects["interaction_share"] = (
            effects["psi_eAc_eB"] / effects["E_AB"] if effects["E_AB"] else None
        )
        save(tag, result, "baseline_comparison", baselines(c, result), start)
    else:
        from pdxmodel.diagnostics import run_diagnostics

        run_diagnostics(tag, c, result, section, workers)


def cv_job(arg):
    (frame, held), seed = arg
    cfg = replace(CONFIG, seed=int(seed.generate_state(1)[0]), growth_laws=("logistic",))
    if held is None:
        cut = (
            frame.groupby(["pdx_id", "treatment"], observed=True).day.transform("max")
            * cfg.horizon_fraction
        )
        train = Cohort.from_frame(frame[frame.day <= cut])
        test = Cohort.from_frame(frame)
        mask = (frame.day > cut).to_numpy()
    else:
        which = frame.pdx_id.isin(held)
        train = Cohort.from_frame(frame[~which])
        test = Cohort.from_frame(frame[which])
        mask = (test.frame.treatment == "A+B").to_numpy()
    law, controls, _ = fit_controls(train, cfg)
    x, _, _ = fit_joint(train, law, controls, cfg)
    null, _ = fit_bliss_null(train, law, x, cfg)
    if held is not None:
        # fit_controls uses only untreated rows. Treatment baselines are initial conditions.
        _, growth, _ = fit_controls(test, cfg)
        x = np.r_[growth, x[-3:]]
        null = np.r_[growth, null[-3:]]

    def score(params):
        pred = solve_cohort(params, test, law, cfg)[mask]
        obs = test.observed[mask]
        return dict(
            n=len(obs),
            sse=float(np.sum(np.log(pred / obs) ** 2)),
            absolute=float(np.sum(np.abs(pred - obs))),
        )

    return dict(held=held, free=score(x), null=score(null))


def cv(tag, c, result, workers):
    t = perf_counter()
    splits = np.array_split(np.random.default_rng(CONFIG.seed).permutation(c.lines), CONFIG.folds)
    horizon, *folds = jobs(
        cv_job, [(c.frame, None)] + [(c.frame, s.tolist()) for s in splits], workers
    )

    def aggregate(rows, name):
        n = sum(row[name]["n"] for row in rows)
        return dict(
            n=n,
            rmse_log=np.sqrt(sum(row[name]["sse"] for row in rows) / n),
            mae_mm3=sum(row[name]["absolute"] for row in rows) / n,
        )

    value = dict(
        folds=folds,
        horizon_fraction=CONFIG.horizon_fraction,
        law="logistic",
        temporal={k: aggregate([horizon], k) for k in ("free", "null")},
        cohort={k: aggregate(folds, k) for k in ("free", "null")},
    )
    save(tag, result, "cv_metrics", value, t)


def recycled(fn, args, workers):
    """Bound native solver memory on Windows and keep the input order."""
    for i in range(0, len(args), 6 * workers):
        with ProcessPoolExecutor(max_workers=workers) as pool:
            yield from pool.map(fn, args[i : i + 6 * workers])


def benchmark(fn, tasks, workers, seed, cache=None):
    args = list(zip(tasks, np.random.SeedSequence(seed).spawn(len(tasks)), strict=True))
    t = perf_counter()
    n = min(5, len(tasks))

    def compute(items):
        if workers == 1 and len(tasks) < 5:
            return map(fn, items)
        return recycled(fn, items, workers)

    first = list(compute(args[:n]))
    elapsed = perf_counter() - t
    bench = dict(
        n=n, seconds=elapsed, estimated_total_sec=len(tasks) * elapsed / n, workers=workers
    )
    print(fn.__name__, bench, flush=True)
    if cache is None:
        return first + list(compute(args[n:])), bench
    cache.parent.mkdir(exist_ok=True, parents=True)
    done = json.loads(cache.read_text()) if cache.exists() else []
    rows = [v.tolist() if v is not None else None for v in first] + done[n:]
    for v in compute(args[len(rows) :]):
        rows.append(v.tolist() if v is not None else None)
        tmp = cache.with_suffix(".tmp")
        tmp.write_text(json.dumps(rows))
        tmp.replace(cache)
        if len(rows) % 25 == 0:
            print("bootstrap", len(rows), flush=True)
    return rows, bench
