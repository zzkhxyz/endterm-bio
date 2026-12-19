"""Diagnostics for tagged joint fits."""

from time import perf_counter
from types import SimpleNamespace
from pdxmodel.model import solve_cohort
from pdxmodel.uncertainty import block_wild_bootstrap
from pdxmodel.validation import vector, save


def run_diagnostics(tag, c, result, section, workers):
    t = perf_counter()
    law = result["growth_model"]
    x = vector(c, result, law)
    if section == "bootstrap":
        fit = SimpleNamespace(parameters=x, growth=law, predicted=solve_cohort(x, c, law))
        output = block_wild_bootstrap(fit, c, workers=workers)
        save(tag, result, "bootstrap_uncertainty", output, t)
    elif section == "power":
        from pdxmodel.simulation import power

        save(tag, result, "power_analysis", power(c, result, workers), t)
    else:
        diagnostics(tag, c, result, x, law, t, workers)


def expand(z, n, fixed):
    """Project a reduced parameter vector into the standard vectorized solver layout."""
    import numpy as np

    k = z[n] if fixed is None else fixed
    return np.r_[z[:n], np.full(n, k), z[-3:]]


def constrained(c, x, law, fixed=None):
    import numpy as np
    from scipy.optimize import least_squares
    from scipy.stats import chi2
    from pdxmodel.config import CONFIG
    from pdxmodel.fit import grouped_jacobian, residuals, information_criteria
    from pdxmodel.model import parameter_bounds

    n = c.n_lines
    lo, hi = parameter_bounds(n, CONFIG, law)
    mask = np.r_[np.arange(n + int(fixed is None)), np.arange(len(x) - 3, len(x))]
    low, high = lo[mask], hi[mask]

    def fun(z):
        return residuals(expand(z, n, fixed), c, law)

    def jac(z):
        full = grouped_jacobian(expand(z, n, fixed), c, law, CONFIG)
        reduced = full[:, mask]
        if fixed is None:
            reduced[:, n] = full[:, n : 2 * n].sum(axis=1)
        return reduced

    start = x[mask].copy()
    if fixed is None:
        start[n] = np.median(x[n : 2 * n])
    opt = least_squares(fun, start, jac=jac, bounds=(low, high), x_scale="jac")
    if not opt.success:
        raise RuntimeError("Capacity fit failed")
    point = opt.x
    size = len(opt.fun)
    sse = opt.fun @ opt.fun * CONFIG.sigma_log**2
    stats = information_criteria(sse, size, len(point) + 1)
    out = dict(
        aicc=stats["aicc"] + size,
        bic=stats["bic"] + size,
        psi=point[-1],
        rmse_log=np.sqrt(sse / size),
        K1000=point[n] if fixed is None else fixed,
        parameters=len(point),
        k_lower_bound_count=int(fixed is None and point[n] <= low[n] + CONFIG.bound_tolerance),
        k_upper_bound_count=int(fixed is None and point[n] >= high[n] - CONFIG.bound_tolerance),
    )
    if fixed is None:
        keep = np.arange(len(point)) != n
        trace = []
        for val in np.unique(
            np.r_[np.linspace(low[n], high[n], CONFIG.profile_grid_points), point[n]]
        ):

            def pack(free):
                return np.insert(free, n, val)

            r = least_squares(
                lambda f: fun(pack(f)),
                point[keep],
                jac=lambda f: jac(pack(f))[:, keep],
                bounds=(low[keep], high[keep]),
                x_scale="jac",
            )
            if not r.success:
                raise RuntimeError("Capacity profile failed")
            trace.append([val, max(0.0, size * np.log((r.fun @ r.fun) / (opt.fun @ opt.fun)))])
        out["profile_likelihood"] = dict(
            points=trace, threshold=chi2.ppf(1 - CONFIG.alpha_level, 1)
        )
    return out


def residual_summary(c, res, pred):
    from scipy import stats
    import numpy as np
    from pdxmodel.config import CONFIG

    frame = c.frame.assign(error=res)
    rows = []
    for (line, arm), g in frame.groupby(["pdx_id", "treatment"], observed=True):
        r = g.error.to_numpy()
        lag = stats.pearsonr(r[:-1], r[1:])
        rows.append(
            dict(
                line=line,
                arm=arm,
                lag1=lag.statistic,
                p_nominal=lag.pvalue,
                dw=float(np.diff(r) @ np.diff(r) / (r @ r)),
            )
        )

    def summary(key):
        values = [row[key] for row in rows]
        return dict(mean=np.mean(values), median=np.median(values))

    def spearman(x):
        test = stats.spearmanr(np.abs(res), x)
        return dict(rho=test.statistic, p=test.pvalue)

    q, y = stats.probplot(res, fit=False)
    normal = stats.normaltest(res)
    return dict(
        trajectories=rows,
        lag1=summary("lag1"),
        durbin_watson=summary("dw"),
        fraction_significant=np.mean([r["p_nominal"] < CONFIG.alpha_level for r in rows]),
        normality=dict(method="D'Agostino-Pearson", statistic=normal.statistic, p=normal.pvalue),
        qq=dict(theoretical=q.tolist(), observed=y.tolist()),
        absolute_vs_predicted=spearman(pred),
        absolute_vs_day=spearman(c.days),
        mean_log_pred_minus_observed=frame.groupby("treatment", observed=True)
        .error.mean()
        .to_dict(),
    )


def diag_job(arg):
    (c, law, x, k), _ = arg
    from pdxmodel.fit import grouped_jacobian, residuals
    from pdxmodel.model import parameter_names
    from pdxmodel.config import CONFIG
    from pdxmodel.validation import profile
    import numpy as np

    if k in ("shared_K", "fixed_K"):
        return constrained(
            c, x, law, None if k == "shared_K" else CONFIG.carrying_capacity_1000_bounds[1]
        )
    j = grouped_jacobian(x, c, law, CONFIG)
    r = residuals(x, c, law) * CONFIG.sigma_log
    m = dict(sse_log=r @ r, sigma_unb=np.sqrt((r @ r) / (len(r) - len(x))))
    return profile(c, law, CONFIG, x, m, j, parameter_names(c.lines, law).index(k))


def ridge_correlations(j, lines):
    """Regularize the unit-column Gram matrix, then inspect inverse correlations."""
    import numpy as np

    scaled = j / np.maximum(np.linalg.norm(j, axis=0), np.finfo(float).eps)
    gram = scaled.T @ scaled
    penalty = np.sqrt(np.finfo(float).eps)
    covariance = np.linalg.inv(gram + penalty * np.eye(len(gram)))
    sd = np.sqrt(np.diag(covariance))
    return dict(
        penalty=penalty,
        correlations={
            line: covariance[i, i + len(lines)] / (sd[i] * sd[i + len(lines)])
            for i, line in enumerate(lines)
        },
    )


def diagnostics(tag, c, result, x, law, t, workers):
    from pdxmodel.config import CONFIG
    from pdxmodel.fit import grouped_jacobian, residuals
    from pdxmodel.uncertainty import jacobian_diagnostics
    from pdxmodel.validation import recycled, inputs
    import numpy as np

    pred = solve_cohort(x, c, law)
    r = residuals(x, c, law)
    j = grouped_jacobian(x, c, law, CONFIG)
    jac = jacobian_diagnostics(
        SimpleNamespace(growth=law, parameters=x, residuals=r, jacobian=j), c
    )
    jac["condition_jtj"] = np.linalg.cond(j.T @ j)
    jac["ridge_r_K"] = ridge_correlations(j, c.lines)

    def summarize(law):
        fit = result["joint_growth_comparison"][law]
        m = fit["metrics"]
        return dict(
            aicc=m["full_aicc_mle"],
            bic=m["full_bic_mle"],
            psi=fit["effects"]["psi"],
            rmse_log=m["sigma_mle"],
            **{
                "k_" + b + "_bound_count": sum(
                    v == b for k, v in fit["bounds"].items() if k.startswith("K1000_")
                )
                for b in ("lower", "upper")
            },
        )

    bounds = result["joint_growth_comparison"][law]["bounds"]
    reps = []
    for side in ("lower", "upper", "interior"):
        line = next((line for line in c.lines if bounds["K1000_" + line] == side), None)
        if line:
            reps.extend(["r_" + line, "K1000_" + line])
    names = ["fixed_K", "shared_K", "e_A", "e_B", "psi", *reps]
    outputs = dict(
        zip(
            names,
            recycled(diag_job, [((c, law, x, name), None) for name in names], workers),
            strict=True,
        )
    )
    structures = dict(
        free_K=summarize(law),
        exponential=summarize("exponential"),
        shared_K=outputs.pop("shared_K"),
        fixed_K=outputs.pop("fixed_K"),
    )
    result = inputs(tag)[1]
    result["jacobian_uncertainty"] = jac
    result["residual_diagnostics"] = residual_summary(c, r * CONFIG.sigma_log, pred)
    result["identifiability_diagnostics"].update(structures=structures, profiles=outputs)
    save(tag, result, "identifiability_diagnostics", result["identifiability_diagnostics"], t)
