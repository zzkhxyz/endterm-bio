"""Build tables, macros and a compact landing-page contract from checked fits."""

import json
from time import perf_counter
import numpy as np
import pandas as pd
from pdxmodel.config import CONFIG
from pdxmodel.data import CSV_PATH, ANALYSIS_ROOT, SOURCE_SHA256
from pdxmodel.checkpoint import effect_macros
from pdxmodel.validation import OUT, inputs, vector
from pdxmodel.model import solve_cohort
from pdxmodel.plots import COLORS
from pdxmodel.provenance import provenance

TAGS = {
    "brca29": ("BRCA-29", "primary"),
    "gc23": ("GC-23", "validation"),
    "brca10": ("BRCA-10", "original"),
}
OUTPUT = ANALYSIS_ROOT / "outputs"
TABLES = OUTPUT / "tables"
REPORT = ANALYSIS_ROOT.parent / "report"


def selection(tag):
    return json.loads((CSV_PATH.parent / tag / "selection.json").read_text(encoding="utf8"))


def compare_row(tag, r):
    effects, m, b = r["effects"], r["metrics"], r["baseline_comparison"]
    tips = r["dose_sweep"]["logistic"]["tipping_points"]
    s = r["identifiability_diagnostics"]["structures"]["free_K"]
    return dict(
        tag=tag,
        label=TAGS[tag][0],
        role=TAGS[tag][1],
        n=r["n_lines"],
        points=m["n_observations"],
        law=r["growth_model"],
        joint_law=r["joint_winner"],
        psi=effects["psi"],
        share=effects["interaction_share"],
        equal=r["dose_assumption_sensitivity"]["equal_dose_psi_point"],
        alpha_mle=tips["lrt_mle_sigma_p"],
        alpha_fixed=tips["lrt_fixed_sigma_p"],
        alpha_aicc=tips["delta_aicc_mle"],
        p_mle=m["lrt_mle_sigma_p"],
        p_fixed=m["lrt_fixed_sigma_p"],
        p_f=m["f_test_p"],
        aicc=m["full_aicc_mle"],
        delta_aicc=m["delta_aicc_mle"],
        delta_bic=m["delta_bic_mle"],
        rmse=m["sigma_mle"],
        low_k=s["k_lower_bound_count"] / r["n_lines"],
        high_k=s["k_upper_bound_count"] / r["n_lines"],
        bootstrap=r["bootstrap_uncertainty"]["ci95"]["psi"],
        **{k: b["exact"]["common_day"][k]["fraction_positive"] for k in ("Bliss", "HSA")},
    )


def render_macros(results, rows, relaxed):
    r = results["brca29"]
    meta = selection("brca29")
    effects = r["effects"]
    wide = r["identifiability_diagnostics"]["wide_K"]["effects"]
    power = r["power_analysis"]
    null = [row for row in power["rows"] if row["psi_true"] == 0]
    matched = next(v for v in null if v["M"] == r["n_lines"] and v["n"] == 1)
    slope = meta["highlight_lines"]["X-3078"]
    low, high, n = slope["slope_windows_min_max_n"]["A+B"]
    stats = r["residual_diagnostics"]
    macros = dict(
        Alpha=CONFIG.combo_a_dose_ratio,
        Scale=CONFIG.sigma_log,
        Kappa=CONFIG.kill_ceiling_per_day,
        Mutation=CONFIG.mutation_per_day,
        Eta=CONFIG.resistant_kill_fraction,
        Resistant=CONFIG.initial_resistant_fraction,
        SourceRows=meta["source_rows"],
        Nseries=meta["funnel"]["all_series"],
        Zeros=meta["data_quality_audit"]["nonpositive"]["global"]["series"],
        Slope=f"{slope['slopes_after_day_40_mm3_per_day']['A+B']:.2f}",
        FirstDay=int(low),
        LastDay=int(high),
        SlopeN=n,
        PowerN=power["requested_per_cell"],
        PowerTotal=sum(v["completed"] for v in power["rows"]),
        NullFixed=f"{matched['fixed']:.2f}",
        NullMLE=f"{matched['mle']:.2f}",
        NullF=f"{matched['f']:.2f}",
        NullBliss=f"{matched['empirical']:.2f}",
        NullUpper=f"{matched['ci95']['mle'][1]:.2f}",
        WidePsi=f"{wide['psi']:.2f}",
        Lag=f"{stats['lag1']['median']:.2f}",
        DW=f"{stats['durbin_watson']['median']:.2f}",
        WideTerm=f"{wide['psi_eAc_eB']:.4f}",
        BaseTerm=f"{effects['psi_eAc_eB']:.4f}",
        BaseProduct=f"{effects['eAc_eB']:.5f}",
        WideProduct=f"{wide['eAc_eB']:.5f}",
        SharedK=f"{r['identifiability_diagnostics']['structures']['shared_K']['K1000']:.2f}",
        Seed=CONFIG.seed,
        Replicas=CONFIG.bootstrap_replicates,
        TrainPct=round(CONFIG.horizon_fraction * 100),
        Folds=CONFIG.folds,
        PrimaryLines=r["n_lines"],
        PrimaryPsi=f"{effects['psi']:.2f}",
        PrimaryP=f"{r['metrics']['lrt_mle_sigma_p']:.4f}",
        PrimaryRMSE=f"{r['metrics']['sigma_mle']:.3f}",
        DeltaA=f"{r['metrics']['delta_aicc_mle']:.2f}",
        DeltaB=f"{r['metrics']['delta_bic_mle']:.2f}",
        Critical=f"{rows[0]['alpha_mle'][0]:.3f}",
        Second=f"{rows[0]['alpha_mle'][1]:.3f}",
        Gap=f"{r['dose_assumption_sensitivity']['equal_dose_psi_point']:.2f}",
        Excluded=sum(v["p_mle"] >= CONFIG.alpha_level for v in r["lolo_influence"]["rows"]),
        BrRelax=f"{relaxed[0]['effects']['psi']:.2f}",
        GcRelax=f"{relaxed[1]['effects']['psi']:.2f}",
        DaysControl=meta["data_quality_audit"]["last_day"]["control"]["median"],
        DaysCombo=meta["data_quality_audit"]["last_day"]["A+B"]["median"],
        SourceHash=SOURCE_SHA256,
    )

    if high := power.get("fpr_high_precision"):
        macros["PrecisionN"] = high["completed"]
        for k, label in (
            ("fixed", "Fixed"),
            ("mle", "MLE"),
            ("f", "Ftest"),
            ("empirical", "Empirical"),
        ):
            macros["Reject" + label] = high["counts"][k]
            macros["Rate" + label] = f"{100 * high[k]:.1f}"
            macros["Wilson" + label] = ", ".join(f"{100 * x:.2f}" for x in high["ci95"][k])

    def table(key, lines):
        macros[key] = "\n".join(" & ".join(str(x) for x in fields) + r"\\" for fields in lines)

    table(
        "EffectTable",
        [
            [
                v["label"],
                *(
                    f"{results[v['tag']]['effects'][key]:.4f}"
                    for key in ("e_A", "e_B", "e_Ac", "bliss_term", "psi_eAc_eB", "E_AB")
                ),
                f"{v['share']:.1%}".replace("%", r"\%"),
            ]
            for v in rows
        ],
    )
    table(
        "FitTable",
        [
            [
                v["label"],
                v["points"],
                f"{v['psi']:.2f}",
                f"{v['equal']:.2f}",
                *(f"{v[k]:.3g}" for k in ("p_fixed", "p_mle", "p_f")),
                f"{v['rmse']:.3f}",
            ]
            for v in rows
        ],
    )
    table(
        "ValidationTable",
        [
            [
                v["label"],
                *(
                    f"{results[v['tag']]['cv_metrics'][test][fit]['rmse_log']:.3f}"
                    for test in ("temporal", "cohort")
                    for fit in ("free", "null")
                ),
                f"[{v['bootstrap'][0]:.2f}, {v['bootstrap'][1]:.2f}]",
            ]
            for v in rows
        ],
    )
    table(
        "Crossings",
        [
            [
                v["label"],
                law.title(),
                *(
                    ", ".join(f"{x:.3f}" for x in arr) or "none"
                    for arr in results[v["tag"]]["dose_sweep"][law]["tipping_points"].values()
                ),
            ]
            for v in rows
            for law in ("logistic", "gompertz")
        ],
    )
    table(
        "BaselineTable",
        [
            [
                v["label"],
                b["exact"]["n"],
                *(b["exact"]["common_day"][k]["positive"] for k in ("Bliss", "HSA")),
                *(b["mrecist"]["A+B"].get(k, 0) for k in ("CR", "PR", "SD", "PD")),
            ]
            for v in rows
            for b in [results[v["tag"]]["baseline_comparison"]]
        ],
    )
    return effect_macros(results["brca10"]) + "".join(
        "\\newcommand{\\" + key + "}{" + str(val) + "}\n" for key, val in macros.items()
    )


def publish():
    start = perf_counter()
    TABLES.mkdir(parents=True, exist_ok=True)
    (OUTPUT / "cohorts").mkdir(exist_ok=True)
    results = {}
    rows = []
    for tag in TAGS:
        c, r = inputs(tag)
        law = r["growth_model"]
        pred = solve_cohort(vector(c, r, law), c, law)
        e = r["effects"]
        info = r["identifiability_diagnostics"]
        free = info["structures"]["free_K"]
        r["summary"] = dict(
            psi_point=e["psi"],
            psi_bootstrap_ci95=r["bootstrap_uncertainty"]["ci95"]["psi"],
            psi_profile_ci95=info["profiles"]["psi"]["profile"],
            lrt_p_value=r["metrics"]["lrt_mle_sigma_p"],
            e_a=e["e_A"],
            e_b=e["e_B"],
            e_a_at_combo_dose=e["e_Ac"],
            bliss_effect=e["bliss_term"],
            fitted_combo_effect=e["E_AB"],
            rmse_log_volume=r["metrics"]["sigma_mle"],
            capacity_parameters_at_bound=free["k_lower_bound_count"] + free["k_upper_bound_count"],
            conclusion="Conditional interaction. The bootstrap interval includes zero.",
        )
        r["treatment_colors"] = COLORS
        r["trajectories"] = (
            c.frame[["pdx_id", "treatment", "day"]]
            .assign(
                observed_mm3=c.observed,
                predicted_mm3=pred,
                weighted_log_residual=np.log(pred / c.observed) / CONFIG.sigma_log,
            )
            .to_dict("records")
        )
        r["section_provenance"]["publication"] = provenance(tag, SOURCE_SHA256, start)
        rows.append(compare_row(tag, r))
        results[tag] = r
        for section, values in (
            ("lolo", r["lolo_influence"]["rows"]),
            ("dose", [dict(law=key, **d) for key, s in r["dose_sweep"].items() for d in s["rows"]]),
            ("baselines", r["baseline_comparison"]["rows"]),
            ("constants", r["fixed_assumption_sensitivity"]),
        ):
            pd.json_normalize(values).to_csv(
                TABLES / f"{tag}_{section}.csv", index=False, float_format="%.8g"
            )
    relaxed = [inputs(tag)[1] for tag in ("brca37", "gc25")]
    power = results["brca29"]["power_analysis"]
    pd.json_normalize(power["rows"]).to_csv(TABLES / "power.csv", index=False)
    if "fpr_high_precision" in power:
        pd.json_normalize([power["fpr_high_precision"]]).to_csv(TABLES / "fpr.csv", index=False)
    for tag, r in results.items():
        r["validation_gc"] = rows[1]
        if tag != "brca29":
            r["power_reference"] = "brca29"
        payload = json.dumps(r, separators=(",", ":"), allow_nan=False) + "\n"
        for root in (OUTPUT / "cohorts", OUT):
            (root / f"{tag}.json").write_text(payload, encoding="utf8")
    pd.DataFrame(rows).to_csv(TABLES / "comparison.csv", index=False)
    overview = dict(
        primary="brca29",
        comparison=rows,
        alpha=CONFIG.combo_a_dose_ratio,
        provenance=provenance("comparison", SOURCE_SHA256, start),
    )
    payload = json.dumps(overview, indent=2, allow_nan=False) + "\n"
    for root in (OUTPUT, OUT.parent):
        (root / "results_summary.json").write_text(payload, encoding="utf8")
    (REPORT / "results_macros.tex").write_text(
        render_macros(results, rows, relaxed), encoding="utf8"
    )
    return results, rows


if __name__ == "__main__":
    from pdxmodel.plots import publication_figures

    publication_figures(*publish(), OUTPUT / "figures")
