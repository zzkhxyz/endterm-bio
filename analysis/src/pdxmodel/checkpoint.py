"""Tagged joint fits. The archived single-cohort export is never overwritten."""

import json
import logging
from dataclasses import asdict, replace
from time import perf_counter

import numpy as np
import pandas as pd

from pdxmodel.config import CONFIG
from pdxmodel.data import ANALYSIS_ROOT, CSV_PATH, SOURCE_SHA256, sha256
from pdxmodel.fit import fit_controls, fit_joint, fit_bliss_null, nested_tests
from pdxmodel.model import Cohort, parameter_names, parameter_bounds, effect_diagnostics
from pdxmodel.provenance import provenance


def compare(c, law, controls, cfg, starts, warm=None):
    log = []
    x, res, _ = fit_joint(c, law, controls, cfg, multistart=starts, diagnostics=log, warm=warm)
    null_log = {}
    null, r0 = fit_bliss_null(c, law, x, cfg, diagnostics=null_log)
    metrics = nested_tests(
        res @ res * cfg.sigma_log**2, r0 @ r0 * cfg.sigma_log**2, len(res), len(x), cfg
    )
    metrics.update(n_parameters_full=len(x), n_observations=len(res))
    names = parameter_names(c.lines, law)
    lo, hi = parameter_bounds(c.n_lines, cfg, law)
    bounds = {
        name: (
            "lower"
            if v - a <= cfg.bound_tolerance
            else "upper"
            if b - v <= cfg.bound_tolerance
            else "interior"
        )
        for name, v, a, b in zip(names, x, lo, hi, strict=True)
    }
    effects = effect_diagnostics(*x[-3:], cfg)
    logging.info("%s %s p_mle=%g", law, effects, metrics["lrt_mle_sigma_p"])
    return dict(
        parameters=dict(zip(names, x.tolist(), strict=True)),
        null_parameters=dict(zip(names, null.tolist(), strict=True)),
        metrics=metrics,
        bounds=bounds,
        effects=effects,
        starts=log,
        null_fit=null_log,
        psi_range=np.ptp([s["psi"] for s in log]),
        converged=any(s["success"] for s in log),
        clip_combo=cfg.clip_combo,
        capacity_bounds=cfg.carrying_capacity_1000_bounds,
        psi_bounds=cfg.interaction_bounds,
    )


def effect_macros(result):
    keys = {
        "EffectA": "e_A",
        "EffectB": "e_B",
        "ComboA": "e_Ac",
        "ProductAB": "eAc_eB",
        "BlissTerm": "bliss_term",
        "InteractionTerm": "psi_eAc_eB",
        "TotalEffect": "E_AB",
        "KillRate": "kill_per_day",
        "AuditPsi": "psi",
    }
    values = {k: result["effects"][v] for k, v in keys.items()}
    values["UncappedPsi"] = result["identifiability_diagnostics"]["unclipped"]["effects"]["psi"]
    return "".join(f"\\newcommand{{\\{k}}}{{{v:.6f}}}\n" for k, v in values.items())


def checkpoint_outputs(tag, result, c):
    if tag == "brca10":
        path = ANALYSIS_ROOT.parent / "report/results_macros.tex"
        path.write_text(effect_macros(result), encoding="utf-8")
    if tag == "brca29":
        from pdxmodel.plots import plot_highlights
        from pdxmodel.model import solve_cohort

        x = np.asarray(
            [result["parameters"][key] for key in parameter_names(c.lines, result["growth_model"])]
        )
        pred = solve_cohort(x, c, result["growth_model"])
        plot_highlights(c, pred, ANALYSIS_ROOT / "outputs/figures")


def export_fit(tag, starts):
    started = perf_counter()
    path = CSV_PATH.parent / tag / CSV_PATH.name
    if tag == "brca10" and not path.exists():
        path = CSV_PATH
    c = Cohort.from_frame(pd.read_csv(path))
    law, controls, scores = fit_controls(c, CONFIG, all_estimates=True)
    fits = {k: compare(c, k, x, CONFIG, starts) for k, x in controls.items()}
    best = min(fits, key=lambda k: fits[k]["metrics"]["full_aicc_mle"])
    selected = fits[law]
    warm = np.array(list(selected["parameters"].values()))
    variants = {
        "unclipped": replace(CONFIG, clip_combo=False),
        "wide_psi": replace(CONFIG, interaction_bounds=CONFIG.wide_interaction),
        "wide_K": replace(CONFIG, carrying_capacity_1000_bounds=CONFIG.wide_capacity),
        "wide_both": replace(
            CONFIG,
            interaction_bounds=CONFIG.wide_interaction,
            carrying_capacity_1000_bounds=CONFIG.wide_capacity,
        ),
    }
    checks = {k: compare(c, law, controls[law], v, 1, warm) for k, v in variants.items()}
    result = dict(
        growth_model=law,
        joint_winner=best,
        control_growth_comparison=scores,
        joint_growth_comparison=fits,
        identifiability_diagnostics=checks,
        parameters=selected["parameters"],
        metrics=selected["metrics"],
        effects=selected["effects"],
        fixed_assumptions=asdict(CONFIG),
        n_lines=c.n_lines,
        processed_sha256=sha256(path),
        interpretation="Growth selected by control AICc. Joint ranking reported separately. "
        "Fixed sigma below log RMSE inflates the LR statistic. MLE criteria count sigma. "
        "All tests assume independent Gaussian log errors and are nominal.",
        provenance=provenance(tag, SOURCE_SHA256, started),
    )
    out = ANALYSIS_ROOT.parent / "web/public/data/cohorts" / f"{tag}.json"
    out.parent.mkdir(exist_ok=True, parents=True)
    out.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    checkpoint_outputs(tag, result, c)
    logging.info("%s control=%s joint=%s elapsed=%.1fs", tag, law, best, perf_counter() - started)
