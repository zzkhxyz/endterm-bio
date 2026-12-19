"""Build publication tables from saved fits without running the optimizer."""

import json
from pathlib import Path
import qrcode

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
tags = ["brca10", "brca29", "gc23"]
main = tags[1:]
arms = ["control", "A", "B", "A+B"]


def load(p):
    return json.loads((ROOT / p).read_text(encoding="utf8"))


rs = {t: load(f"web/public/data/cohorts/{t}.json") for t in tags + ["brca37", "gc25"]}
sel = {t: load(f"analysis/data/processed/{t}/selection.json") for t in tags}
br = rs["brca29"]
pw = br["power_analysis"]
tex = []
md = [
    "# Сводные результаты НИРС",
    "Знак разности критериев: нулевая модель минус свободная. Логистический рост, если не указано иное. Доли приведены в единицах. Интервалы имеют уровень 95%.",
]


def fmt(x):
    return f"{x:.4g}" if isinstance(x, float) else str(x)


def interval(x):
    return "[" + ", ".join(f"{v:.2f}" for v in x) + "]"


def table(key, title, header, rows):
    rows = [[fmt(x) for x in row] for row in rows]
    header = header.split("|")
    assert all(len(row) == len(header) for row in rows), key
    md.extend(
        [
            "",
            "## " + title,
            "",
            " | ".join(header),
            " | ".join(["---"] * len(header)),
            *[" | ".join(row) for row in rows],
        ]
    )

    def esc(x):
        return x.replace("_", r"\_").replace("%", r"\%")

    body = (
        "\n".join(" & ".join(map(esc, row)) + r"\\" for row in [header])
        + r"\midrule"
        + "\n"
    )
    body += "\n".join(" & ".join(map(esc, row)) + r"\\" for row in rows)
    tex.append(
        r"\newcommand{\Tab"
        + key
        + r"}{\begin{tabular}{l"
        + "r" * (len(header) - 1)
        + r"}\toprule "
        + body
        + r"\bottomrule\end{tabular}}"
    )


audit = {t: s["data_quality_audit"] for t, s in sel.items()}
v = audit["brca29"]["nonpositive"]
table(
    "Zero",
    "Серии с нулями и исключённые квартеты",
    "Набор|Контроль|A|B|A+B|Прочие|Всего",
    [
        [t, *[d.get(a, {}).get("series", 0) for a in arms + ["other"]], n]
        for t, d, n in [("Все серии", v["global_by_arm"], v["global"]["series"])]
        + [
            (
                t,
                audit[t]["nonpositive"]["excluded_by_arm"],
                audit[t]["nonpositive"]["excluded_quartets"],
            )
            for t in main
        ]
    ],
)
table(
    "Quality",
    "Медианы последнего дня и баланс исходных объёмов",
    "Набор|Контроль|A|B|A+B|p Краскела|Точек в окне",
    [
        [
            t,
            *[d["last_day"][a]["median"] for a in arms],
            d["kruskal_p"],
            d["points_in_common_window"],
        ]
        for t, d in audit.items()
    ],
)
table(
    "Min",
    "Чувствительность к минимуму наблюдений",
    "Набор|Мин.|Точек|ψ|p MLE|RMSE|ΔAICc|ΔBIC",
    [
        [
            t,
            6 if t in tags else 4,
            m["n_observations"],
            r["effects"]["psi"],
            m["lrt_mle_sigma_p"],
            m["sigma_mle"],
            m["delta_aicc_mle"],
            m["delta_bic_mle"],
        ]
        for t, r in rs.items()
        for m in [r["metrics"]]
    ],
)
table(
    "Law",
    "Совместная подгонка законов роста",
    "Набор|Закон|AICc|BIC|RMSE|ψ|Размах ψ",
    [
        [
            t,
            k,
            m["full_aicc_mle"],
            m["full_bic_mle"],
            m["sigma_mle"],
            z["effects"]["psi"],
            z["psi_range"],
        ]
        for t in tags
        for k, z in rs[t]["joint_growth_comparison"].items()
        for m in [z["metrics"]]
    ],
)
table(
    "Capacity",
    "Структура ёмкости и число оценок на границах",
    "Набор|Модель|AICc|BIC|RMSE|ψ|Низ|Верх",
    [
        [
            t,
            k,
            *[
                z[a]
                for a in (
                    "aicc",
                    "bic",
                    "rmse_log",
                    "psi",
                    "k_lower_bound_count",
                    "k_upper_bound_count",
                )
            ],
        ]
        for t in tags
        for k, z in rs[t]["identifiability_diagnostics"]["structures"].items()
    ],
)
res = {t: rs[t]["residual_diagnostics"] for t in tags}
table(
    "Resid",
    "Остатки, медианы ACF и DW, нормальность",
    "Набор|ACF|DW|Доля знач.|p нормы|ρ объём|p объём|ρ день|p день",
    [
        [
            t,
            d["lag1"]["median"],
            d["durbin_watson"]["median"],
            d["fraction_significant"],
            d["normality"]["p"],
            *[
                d[x][k]
                for x in ("absolute_vs_predicted", "absolute_vs_day")
                for k in ("rho", "p")
            ],
        ]
        for t, d in res.items()
    ],
)
table(
    "Bias",
    "Средняя логарифмическая ошибка прогноза",
    "Набор|Контроль|A|B|A+B",
    [
        [t, *[d["mean_log_pred_minus_observed"][a] for a in arms]]
        for t, d in res.items()
    ],
)
table(
    "Boot",
    "Блочный бутстрэп и границы ψ",
    "Набор|Повторов|Медиана|95% ДИ|Низ, %|Верх, %|Сошлись, %",
    [
        [
            t,
            b["completed_replicates"],
            b["quantiles"][1],
            interval(b["ci95"]["psi"]),
            b["lower_percent"],
            b["upper_percent"],
            b["converged_percent"],
        ]
        for t in tags
        for b in [rs[t]["bootstrap_uncertainty"]]
    ],
)
table(
    "Lolo",
    "Влияние исключения одной линии",
    "Набор|Линия|ψ без линии|Δψ|p MLE|Δp|Сдвиг ΔAICc",
    [
        [
            t,
            *[
                z[a]
                for a in (
                    "line",
                    "psi",
                    "delta_psi",
                    "p_mle",
                    "delta_lrt_mle_p",
                    "delta_aicc_mle",
                )
            ],
        ]
        for t in main
        for z in rs[t]["lolo_influence"]["top3"]
    ],
)
table(
    "Cv",
    "Внешняя ошибка по времени и линиям, свободная и нулевая модели",
    "Набор|Тест|Точек|RMSE св.|RMSE нул.|MAE св.|MAE нул.",
    [
        [
            t,
            k,
            z["free"]["n"],
            *[z[a][m] for m in ("rmse_log", "mae_mm3") for a in ("free", "null")],
        ]
        for t in tags
        for k in ("temporal", "cohort")
        for z in [rs[t]["cv_metrics"][k]]
    ],
)
for key, scheme in [("Exact", "exact"), ("Interp", "interpolated")]:
    table(
        key,
        "Индексы и корреляция с SSE по линии, " + scheme,
        "Набор|Окно|Индекс|Мед.|95% ДИ|Полож.|p|q|ρ",
        [
            [
                t,
                w,
                k,
                z["median"],
                interval(z["ci95"]),
                f"{z['positive']}/{b['n']}",
                z["p"],
                z["q_bh"],
                z["spearman_ode_sse"],
            ]
            for t in tags
            for b in [rs[t]["baseline_comparison"][scheme]]
            for w in ("common_day", "norm_auc")
            for k, z in b[w].items()
        ],
    )
table(
    "Response",
    "Ответ mRECIST",
    "Набор|Группа|CR|PR|SD|PD",
    [
        [
            t,
            a,
            *[
                rs[t]["baseline_comparison"]["mrecist"][a].get(k, 0)
                for k in ("CR", "PR", "SD", "PD")
            ],
        ]
        for t in tags
        for a in arms
    ],
)


def rate(z, k):
    return f"{z[k]:.3f} [" + ",".join(f"{v:.3f}" for v in z["ci95"][k]) + "]"


def power(key, title, rows):
    table(
        key,
        title,
        "M|n|ψ|N|Фикс.|MLE|F|Bliss",
        [
            [
                z["M"],
                z["n"],
                z["psi_true"],
                z["completed"],
                *[rate(z, k) for k in ("fixed", "mle", "f", "empirical")],
            ]
            for z in rows
        ],
    )


power(
    "Null",
    "Нулевая гипотеза, интервалы Уилсона",
    [pw["fpr_high_precision"]] + [z for z in pw["rows"] if z["psi_true"] == 0],
)
power(
    "Power",
    "Мощность при оценке ψ основной когорты",
    [z for z in pw["rows"] if z["psi_true"] == br["effects"]["psi"]],
)
power(
    "Other",
    "Дополнительные сценарии мощности",
    [z for z in pw["rows"] if z["M"] == br["n_lines"] and z["psi_true"] in (2, 5, 10)],
)
table(
    "Genes",
    "Биомаркеры, изменены, профилированы, неизвестны",
    "Ген|BRCA изм.|Проф.|Неизв.|GC изм.|Проф.|Неизв.",
    [
        [
            g,
            *[
                sel[t]["biomarkers"][g][k]
                for t in main
                for k in ("n_altered", "n_profiled", "n_missing")
            ],
        ]
        for g in sel["brca29"]["biomarkers"]
    ],
)
for key, t in zip(["Breast", "Gastric"], main, strict=True):
    r = rs[t]
    par = r["parameters"]
    bounds = r["joint_growth_comparison"]["logistic"]["bounds"]
    ci = r["bootstrap_uncertainty"]["ci95"]
    table(
        key,
        "Параметры линий " + t,
        "Линия|r|ДИ r|K/1000|ДИ K/1000|Граница|A+B",
        [
            [
                z["line"],
                par[a],
                interval(ci[a]),
                par[b],
                interval(ci[b]),
                bounds[b],
                z["mrecist"]["A+B"]["category"],
            ]
            for z in r["baseline_comparison"]["rows"]
            for a, b in [("r_" + z["line"], "K1000_" + z["line"])]
        ],
    )
table(
    "Dose",
    "Профиль по экспозиции BRCA",
    "α|ψ лог.|p лог.|ΔAICc|ΔBIC|ψ Гомп.|p Гомп.",
    [
        [
            a["alpha"],
            a["psi"],
            a["lrt_mle_sigma_p"],
            a["delta_aicc_mle"],
            a["delta_bic_mle"],
            b["psi"],
            b["lrt_mle_sigma_p"],
        ]
        for a, b in zip(
            *[br["dose_sweep"][k]["rows"] for k in ("logistic", "gompertz")],
            strict=True,
        )
    ],
)
table(
    "Oat",
    "Чувствительность к константам",
    "Параметр|Значение|ψ|Гибель|p MLE|RMSE",
    [
        [k, v, z["psi"], z["kill_per_day"], z["p_mle"], z["rmse_log"]]
        for z in br["fixed_assumption_sensitivity"]
        if z["kind"] == "oat"
        for k, v in z["options"].items()
    ],
)
(HERE / "nirs_tables.tex").write_text("\n".join(tex) + "\n", encoding="utf8")
(HERE / "nirs_summary.md").write_text("\n".join(md) + "\n", encoding="utf8")
qrcode.make("https://endterm-bio.vercel.app").save(HERE / "nirs_qr.png")
