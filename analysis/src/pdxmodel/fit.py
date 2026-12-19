"""Two-stage joint parameter estimation and Bliss-null comparison."""

from __future__ import annotations

import logging
from dataclasses import dataclass

import numpy as np
from numpy.typing import NDArray
from scipy.optimize import differential_evolution, least_squares
from scipy.stats import chi2, f, qmc

from pdxmodel.config import CONFIG, ModelConfig
from pdxmodel.model import (
    Cohort,
    control_prediction,
    parameter_bounds,
    solve_cohort,
)

LOGGER = logging.getLogger(__name__)
FloatArray = NDArray[np.float64]


@dataclass(frozen=True)
class FitResult:
    """Full and Bliss-null fit with model-selection diagnostics."""

    growth: str
    parameters: FloatArray
    null_parameters: FloatArray
    residuals: FloatArray
    null_residuals: FloatArray
    jacobian: FloatArray
    predicted: FloatArray
    control_comparison: dict[str, dict[str, float]]
    metrics: dict[str, float]


def residuals(
    parameters: FloatArray,
    cohort: Cohort,
    growth: str,
    config: ModelConfig = CONFIG,
) -> FloatArray:
    """Weighted log-volume residuals for multiplicative caliper error."""
    predicted = solve_cohort(parameters, cohort, growth, config)
    return (np.log(predicted) - np.log(cohort.observed)) / config.sigma_log


def information_criteria(sse: float, n_obs: int, n_params: int) -> dict[str, float]:
    """Gaussian AIC/AICc/BIC up to a model-independent additive constant."""
    base = n_obs * np.log(sse / n_obs)
    aic = base + 2 * n_params
    correction = 2 * n_params * (n_params + 1) / (n_obs - n_params - 1)
    return {
        "sse": float(sse),
        "aic": float(aic),
        "aicc": float(aic + correction),
        "bic": float(base + n_params * np.log(n_obs)),
    }


def nested_tests(sse, null_sse, n, p, config=CONFIG):
    """Raw log-volume SSE. Gaussian likelihoods omit n log(2 pi)."""
    if not (n > p + 2 and min(sse, null_sse) > 0):
        raise ValueError("Need positive SSE and residual degrees of freedom")
    sigma = config.sigma_log
    if not np.isfinite([sse, null_sse]).all() or null_sse < sse:
        raise ValueError(
            "Invalid nested SSE ordering or nonfinite objective. Refit before inference."
        )
    diff = null_sse - sse
    fixed = diff / sigma**2
    mle = n * np.log1p(diff / sse)
    stat = diff * (n - p) / sse
    out = dict(
        sigma_mle=np.sqrt(sse / n),
        sigma_unb=np.sqrt(sse / (n - p)),
        lrt_fixed_sigma=fixed,
        lrt_fixed_sigma_p=chi2.sf(fixed, 1),
        lrt_mle_sigma=mle,
        lrt_mle_sigma_p=chi2.sf(mle, 1),
        f_test=stat,
        f_test_p=f.sf(stat, 1, n - p),
        df_residual=n - p,
        sse_log=sse,
        null_sse_log=null_sse,
    )
    for label, value, k in [("full", sse, p), ("null", null_sse, p - 1)]:
        for kind, base, count in [
            ("fixed", value / sigma**2 + 2 * n * np.log(sigma), k),
            ("mle", n * (1 + np.log(value / n)), k + 1),
        ]:
            out[f"{label}_aicc_{kind}"] = (
                base + 2 * count + 2 * count * (count + 1) / (n - count - 1)
            )
            out[f"{label}_bic_{kind}"] = base + count * np.log(n)
    for key in ("aicc_fixed", "aicc_mle", "bic_fixed", "bic_mle"):
        out["delta_" + key] = out["null_" + key] - out["full_" + key]
    return out


def fit_controls(cohort: Cohort, config: ModelConfig = CONFIG, *, all_estimates=False):
    """Compare candidate growth on untreated series only."""
    n = cohort.n_lines
    estimates: dict[str, FloatArray] = {}
    criteria: dict[str, dict[str, float]] = {}
    for growth in config.growth_laws:
        width = 1 if growth == "exponential" else 2
        per_line: list[FloatArray] = []
        total_sse = 0.0
        total_n = 0
        for line in cohort.lines:
            series = cohort.frame[
                (cohort.frame.pdx_id == line) & (cohort.frame.treatment == "control")
            ]
            days = series["day"].to_numpy(dtype=float)
            observed = series["volume_mm3"].to_numpy(dtype=float)
            baseline = float(observed[0])

            def objective(pair: FloatArray) -> FloatArray:
                predicted = control_prediction(
                    days, baseline, pair[0], 1000.0 * pair[1] if width == 2 else np.inf, growth
                )
                return (np.log(predicted) - np.log(observed)) / config.sigma_log

            estimate = least_squares(
                objective,
                np.asarray([0.03, 3.0][:width]),
                bounds=(
                    [config.growth_rate_bounds[0], config.carrying_capacity_1000_bounds[0]][:width],
                    [config.growth_rate_bounds[1], config.carrying_capacity_1000_bounds[1]][:width],
                ),
                method="trf",
                x_scale="jac",
            )
            if not estimate.success:
                raise RuntimeError(f"Control fit failed for {line} ({growth})")
            per_line.append(estimate.x)
            total_sse += float(np.sum(estimate.fun**2))
            total_n += len(observed)
        matrix = np.asarray(per_line)
        estimates[growth] = matrix.T.ravel()
        criteria[growth] = information_criteria(
            total_sse * config.sigma_log**2, total_n, width * n + 1
        )
        LOGGER.info("Control %s: AICc=%.2f", growth, criteria[growth]["aicc"])
    selected = min(criteria, key=lambda key: criteria[key]["aicc"])
    return selected, estimates if all_estimates else estimates[selected], criteria


@dataclass(frozen=True)
class GlobalObjective:
    """Picklable effect-only DE objective with control parameters held fixed."""

    cohort: Cohort
    growth: str
    control_parameters: FloatArray
    config: ModelConfig

    def __call__(self, effects: FloatArray) -> float:
        parameters = np.concatenate([self.control_parameters, effects])
        try:
            values = residuals(parameters, self.cohort, self.growth, self.config)
        except RuntimeError:
            return 1e20
        return float(np.sum(values**2))


def grouped_jacobian(x, cohort, growth, config):
    """Each line depends only on its own r and K. Perturb disjoint columns together."""
    base = residuals(x, cohort, growth, config)
    n = cohort.n_lines
    ids = cohort.line_index[cohort.obs_series_index]
    jac = np.zeros((len(base), len(x)))
    step = 1e-5 * np.maximum(np.abs(x), 0.01)
    for offset in range(0, len(x) - 3, n):
        idx = slice(offset, offset + n)
        trial = x.copy()
        trial[idx] += step[idx]
        jac[np.arange(len(base)), offset + ids] = (
            residuals(trial, cohort, growth, config) - base
        ) / step[offset + ids]
    for j in range(len(x) - 3, len(x)):
        trial = x.copy()
        trial[j] += step[j]
        jac[:, j] = (residuals(trial, cohort, growth, config) - base) / step[j]
    return jac


def fit_joint(
    cohort: Cohort,
    growth: str,
    controls: FloatArray,
    config: ModelConfig = CONFIG,
    *,
    multistart=1,
    diagnostics=None,
    warm=None,
) -> tuple[FloatArray, FloatArray, FloatArray]:
    """Global DE for shared effects followed by bounded joint TRF refinement."""
    bounds = [config.drug_effect_bounds] * 2 + [config.interaction_bounds]
    if multistart < 1:
        raise ValueError("multistart must be positive")
    global_result = (
        None
        if warm is not None
        else differential_evolution(
            GlobalObjective(cohort, growth, controls, config),
            bounds,
            popsize=config.de_popsize,
            maxiter=config.de_maxiter,
            tol=config.de_tol,
            seed=config.seed,
            workers=1,
            updating="deferred",
            polish=False,
        )
    )
    start = warm if warm is not None else np.concatenate([controls, global_result.x])
    lower, upper = parameter_bounds(cohort.n_lines, config, growth)
    starts = [np.clip(start, lower, upper)]
    if multistart > 1:
        lhs = qmc.LatinHypercube(len(start), seed=config.seed).random(multistart - 1)
        radius = config.start_radius * np.maximum(abs(start), 0.01 * (upper - lower))
        starts.extend(np.clip(start + (2 * lhs - 1) * radius, lower, upper))
    best = None
    for x0 in starts:
        local = least_squares(
            residuals,
            x0,
            args=(cohort, growth, config),
            jac=grouped_jacobian,
            bounds=(lower, upper),
            x_scale="jac",
            max_nfev=1000,
        )
        if diagnostics is not None:
            diagnostics.append(
                dict(
                    success=bool(local.success),
                    status=int(local.status),
                    nfev=int(local.nfev),
                    cost=local.cost,
                    gradient_norm=np.linalg.norm(local.grad),
                    optimality=local.optimality,
                    psi=local.x[-1],
                )
            )
        if best is None or (not local.success, local.cost) < (not best.success, best.cost):
            best = local
    if not best.success:
        raise RuntimeError(f"No converged joint fit for {growth}")
    return best.x, best.fun, best.jac


def fit_bliss_null(
    cohort: Cohort,
    growth: str,
    start_full: FloatArray,
    config: ModelConfig = CONFIG,
    *,
    diagnostics=None,
) -> tuple[FloatArray, FloatArray]:
    """Refit every other parameter under ψ=0."""
    lower, upper = parameter_bounds(cohort.n_lines, config, growth)

    def objective(free: FloatArray) -> FloatArray:
        return residuals(np.append(free, 0.0), cohort, growth, config)

    result = least_squares(
        objective,
        start_full[:-1],
        jac=lambda x: grouped_jacobian(np.append(x, 0.0), cohort, growth, config)[:, :-1],
        bounds=(lower[:-1], upper[:-1]),
        method="trf",
        x_scale="jac",
        max_nfev=1000,
    )
    if not result.success:
        raise RuntimeError(f"Bliss null did not converge for {growth}")
    if diagnostics is not None:
        diagnostics.update(
            success=True,
            status=int(result.status),
            nfev=int(result.nfev),
            cost=result.cost,
            gradient_norm=np.linalg.norm(result.grad),
        )
    return np.append(result.x, 0.0), result.fun


def run_fit(cohort: Cohort, config: ModelConfig = CONFIG, *, multistart=1) -> FitResult:
    """Run growth selection, full joint fit, and nested Bliss-null test."""
    growth, controls, comparison = fit_controls(cohort, config)
    parameters, full_residuals, jacobian = fit_joint(
        cohort, growth, controls, config, multistart=multistart
    )
    null_parameters, null_residuals = fit_bliss_null(cohort, growth, parameters, config)
    n_obs = len(cohort.observed)
    k_full = len(parameters)
    full = information_criteria(float(np.sum(full_residuals**2)), n_obs, k_full)
    null = information_criteria(float(np.sum(null_residuals**2)), n_obs, k_full - 1)
    lr = max(0.0, n_obs * np.log(null["sse"] / full["sse"]))
    metrics = {
        **{f"full_{key}": value for key, value in full.items()},
        **{f"bliss_{key}": value for key, value in null.items()},
        "delta_aic_bliss_minus_full": null["aic"] - full["aic"],
        "delta_bic_bliss_minus_full": null["bic"] - full["bic"],
        "likelihood_ratio": lr,
        "lrt_p_value": float(chi2.sf(lr, 1)),
        "n_observations": n_obs,
        "n_parameters_full": k_full,
        **nested_tests(
            full["sse"] * config.sigma_log**2,
            null["sse"] * config.sigma_log**2,
            n_obs,
            k_full,
            config,
        ),
    }
    return FitResult(
        growth=growth,
        parameters=parameters,
        null_parameters=null_parameters,
        residuals=full_residuals,
        null_residuals=null_residuals,
        jacobian=jacobian,
        predicted=solve_cohort(parameters, cohort, growth, config),
        control_comparison=comparison,
        metrics=metrics,
    )
