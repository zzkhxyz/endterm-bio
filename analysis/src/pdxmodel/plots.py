"""Publication-ready diagnostic figures from fitted model output."""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import stats

from pdxmodel.fit import FitResult
from pdxmodel.model import ARM_ORDER, Cohort, parameter_names

COLORS = {"control": "#8b95a5", "A": "#0071e3", "B": "#ff375f", "A+B": "#28a745"}


def _style() -> None:
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.edgecolor": "#c8cdd3",
            "axes.labelcolor": "#303846",
            "text.color": "#18202d",
            "xtick.color": "#657080",
            "ytick.color": "#657080",
            "figure.facecolor": "white",
            "axes.facecolor": "white",
            "savefig.facecolor": "white",
            "font.size": 10,
        }
    )


def _save(fig: plt.Figure, out_dir: Path, stem: str) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_dir / f"{stem}.png", dpi=180, bbox_inches="tight")
    svg_path = out_dir / f"{stem}.svg"
    fig.savefig(svg_path, bbox_inches="tight")
    svg_path.write_text(
        "\n".join(line.rstrip() for line in svg_path.read_text(encoding="utf-8").splitlines())
        + "\n",
        encoding="utf-8",
    )
    plt.close(fig)


def plot_highlights(cohort, predicted, out_dir):
    """Show all available arms of the Gao cases also discussed by Yavuz et al."""
    from pdxmodel.data import HIGHLIGHTS

    _style()
    frame = cohort.frame.assign(prediction=predicted)
    ids = [k for k in HIGHLIGHTS if k in cohort.lines]
    if not ids:
        return
    fig, axes = plt.subplots(
        len(ids), 1, squeeze=False, figsize=(7, 4 * len(ids)), layout="constrained"
    )
    for line, ax in zip(ids, axes[:, 0], strict=True):
        for arm in ARM_ORDER:
            part = frame[(frame.pdx_id == line) & (frame.treatment == arm)]
            ax.scatter(part.day, part.volume_mm3, s=18, color=COLORS[arm])
            ax.plot(part.day, part.prediction, color=COLORS[arm], label=arm)
        ax.axvline(40, color="#777777", linestyle=":", linewidth=1)
        ax.set(
            title=f"{line}  |  Gao et al.  |  measured points and fitted curves",
            xlabel="Day",
            ylabel="Volume (mm³)",
        )
        ax.legend(frameon=False)
    _save(fig, out_dir, "highlight_cases")


def plot_fit(fit: FitResult, cohort: Cohort, out_dir: Path) -> None:
    """Show measured points and fitted lines for every PDX and treatment."""
    _style()
    fig, axes = plt.subplots(5, 2, figsize=(13, 18), sharex=False)
    frame = cohort.frame.reset_index(drop=True)
    for ax, line in zip(axes.flat, cohort.lines, strict=True):
        for arm in ARM_ORDER:
            mask = (frame.pdx_id == line) & (frame.treatment == arm)
            days = cohort.days[mask]
            observed = cohort.observed[mask]
            predicted = fit.predicted[mask]
            ax.scatter(days, observed, color=COLORS[arm], s=16, alpha=0.8)
            ax.plot(days, predicted, color=COLORS[arm], lw=1.8, label=arm)
        ax.set_title(str(line), loc="left", weight="bold")
        ax.set_xlabel("Days after first treatment")
        ax.set_ylabel("Tumor volume (mm³)")
        ax.grid(alpha=0.12)
    handles, labels = axes.flat[0].get_legend_handles_labels()
    fig.suptitle("Model versus observed PDX tumor volumes", y=0.998, size=17, weight="bold")
    fig.legend(
        handles, labels, loc="upper center", bbox_to_anchor=(0.5, 0.982), ncol=4, frameon=False
    )
    fig.tight_layout(rect=(0, 0, 1, 0.955))
    _save(fig, out_dir, "model_vs_data")


def plot_residuals(fit: FitResult, cohort: Cohort, out_dir: Path) -> None:
    """Inspect residuals versus time/fitted value and a normal QQ plot."""
    _style()
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.4))
    residual = fit.residuals
    axes[0].scatter(cohort.days, residual, alpha=0.45, s=14, color="#0071e3")
    axes[0].set(xlabel="Day", ylabel="Weighted log residual", title="Residual versus time")
    axes[1].scatter(np.log(fit.predicted), residual, alpha=0.45, s=14, color="#ff375f")
    axes[1].set(
        xlabel="Log fitted volume", ylabel="Weighted log residual", title="Residual versus fit"
    )
    stats.probplot(residual, dist="norm", plot=axes[2])
    axes[2].set_title("Normal QQ plot")
    for ax in axes[:2]:
        ax.axhline(0, color="#8b95a5", lw=1)
        ax.grid(alpha=0.12)
    fig.tight_layout()
    _save(fig, out_dir, "residuals")


def plot_correlation(
    correlation: list[list[float]], cohort: Cohort, out_dir: Path, growth="logistic"
) -> None:
    """Heatmap of the Jacobian covariance correlation matrix."""
    _style()
    names = parameter_names(cohort.lines, growth)
    fig, ax = plt.subplots(figsize=(10, 9))
    image = ax.imshow(correlation, cmap="coolwarm", vmin=-1, vmax=1)
    ax.set_xticks(range(len(names)), names, rotation=90, fontsize=7)
    ax.set_yticks(range(len(names)), names, fontsize=7)
    ax.set_title("Approximate parameter correlations", weight="bold")
    fig.colorbar(image, ax=ax, label="Pearson correlation")
    fig.tight_layout()
    _save(fig, out_dir, "parameter_correlation")


def plot_sensitivity(sensitivity: list[dict[str, float | str]], out_dir: Path) -> None:
    """Tornado chart for final A+B volume sensitivity."""
    _style()
    ordered = sorted(
        sensitivity, key=lambda row: abs(float(row["normalized_terminal_sensitivity"]))
    )
    names = [str(row["parameter"]) for row in ordered]
    values = [float(row["normalized_terminal_sensitivity"]) for row in ordered]
    fig, ax = plt.subplots(figsize=(9, 8))
    ax.barh(names, values, color=["#0071e3" if v > 0 else "#ff375f" for v in values])
    ax.axvline(0, color="#8b95a5", lw=1)
    ax.set_xlabel("Normalized sensitivity of mean final A+B volume")
    ax.set_title("±10% local parameter sensitivity", weight="bold")
    fig.tight_layout()
    _save(fig, out_dir, "sensitivity_tornado")


def plot_profiles(profiles: dict[str, object], out_dir: Path) -> None:
    """Refitted likelihood-ratio curves for the three shared effects."""
    _style()
    fig, axes = plt.subplots(1, 3, figsize=(14, 4))
    for ax, (name, record) in zip(axes, profiles.items(), strict=True):
        if not isinstance(record, dict):
            continue
        ax.plot(record["fixed_values"], record["likelihood_ratio"], color="#0071e3", marker="o")
        ax.axhline(record["threshold_chi2_95"], color="#ff375f", ls="--", label="95% cutoff")
        if name == "psi":
            ax.axvline(0, color="#8b95a5", ls=":", label="Bliss (ψ=0)")
        ax.set(xlabel=name, ylabel="Profile likelihood ratio", title=name)
        ax.grid(alpha=0.12)
    axes[-1].legend(frameon=False)
    fig.tight_layout()
    _save(fig, out_dir, "profile_likelihood")


def publication_figures(results, rows, out_dir):
    """Regenerate the validation plates from tagged fits and selection audits."""
    from pdxmodel.config import CONFIG
    from pdxmodel.publication import selection

    _style()
    plt.rcParams.update(
        {"svg.hashsalt": "pdx", "axes.titleweight": "bold", "axes.titlelocation": "left"}
    )
    r = results["brca29"]
    blue, pink, green, gray = (COLORS[k] for k in ("A", "B", "A+B", "control"))
    labels = [row["label"] for row in rows]

    def panel(count, width=10, height=3.7):
        fig, axs = plt.subplots(
            1, count, figsize=(width, height), layout="constrained", squeeze=False
        )
        return fig, axs[0]

    fig, axs = panel(2)
    for ax, tag in zip(axs, ("brca29", "gc23"), strict=True):
        f = selection(tag)["funnel"]
        steps = ["Combination recorded"]
        counts = [f["candidate_quartets"]]
        for key, num in f["quartets_removed"].items():
            if num:
                counts.append(counts[-1] - num)
                steps.append(f"After {key.replace('_', ' ')} (-{num})")
        pos = np.arange(len(counts))
        ax.barh(pos, counts, color=[gray] * (len(pos) - 1) + [green], height=0.58)
        ax.set_yticks(pos, steps, fontsize=8)
        for i, v in enumerate(counts):
            ax.text(v + 0.8, i, str(v), va="center", weight="bold")
        ax.set_xlim(0, counts[0] * 1.15)
        ax.set_xticks([])
        ax.invert_yaxis()
        ax.set_title(tag.upper() + "  |  candidate lines")
    fig.suptitle(
        f"{f['raw_rows']:,} observations across {f['all_series']:,} series, {f['eligible_series']:,} eligible series",
        fontsize=13,
    )
    _save(fig, out_dir, "selection_funnel")

    fig, axs = panel(2, 11, 4.3)
    for law, color in [("logistic", blue), ("gompertz", green)]:
        data = r["dose_sweep"][law]
        series = data["rows"]
        a = [d["alpha"] for d in series]
        axs[0].plot(a, [d["psi"] for d in series], ".-", color=color, label=law.title())
        axs[0].fill_between(
            a,
            [d["ci_low"] for d in series],
            [d["ci_high"] for d in series],
            color=color,
            alpha=0.13,
        )
        alpha = data["tipping_points"]["lrt_mle_sigma_p"][0]
        axs[0].axvline(alpha, color=color, lw=1, ls=":")
        axs[0].text(
            alpha, axs[0].get_ylim()[1] * 0.65, f"{alpha:.3f}", color=color, rotation=90, ha="right"
        )
    axs[0].set_title("BRCA-29  |  Interaction and profile limits")
    axs[0].set_ylabel("Interaction ψ")
    axs[0].axhline(0, color=gray, lw=0.7)
    series = r["dose_sweep"]["logistic"]["rows"]
    for key, color, label in (
        ("lrt_mle_sigma_p", blue, "MLE σ"),
        ("lrt_fixed_sigma_p", pink, "Fixed σ"),
    ):
        axs[1].plot(
            a, [-np.log10(max(d[key], 1e-100)) for d in series], ".-", color=color, label=label
        )
    axs[1].plot(a, [d["delta_aicc_mle"] for d in series], ".-", color=green, label="ΔAICc")
    axs[1].set_yscale("symlog", linthresh=2)
    axs[1].axhline(-np.log10(CONFIG.alpha_level), ls=":", lw=1, color=gray)
    axs[1].axhline(0, lw=0.7, color=gray)
    axs[1].set_title("Logistic  |  Evidence changes with dose")
    axs[1].set_ylabel("−log₁₀(p) or ΔAICc, symmetric log scale")
    for ax in axs:
        for v in (CONFIG.combo_a_dose_ratio, 1):
            ax.axvline(v, color=gray, ls="--", lw=0.9)
        ax.set_xlabel("Relative exposure α")
        ax.legend(frameon=False, fontsize=9)
    fig.supxlabel(
        "Rat exposure can saturate. Mouse exposure was not measured in this screen.", fontsize=9
    )
    _save(fig, out_dir, "dose_sweep")

    fig, axs = panel(2, 11, 4)
    grid = r["fixed_assumption_sensitivity"]
    for ax, key, title in zip(
        axs, ("psi", "kill_per_day"), ("Interaction ψ", "Effective kill per day"), strict=True
    ):
        for i, (param, _) in enumerate(CONFIG.oat):
            vals = [g[key] for g in grid if g["kind"] == "oat" and param in g["options"]]
            ax.plot([min(vals), max(vals)], [i, i], color=blue, lw=3)
            ax.scatter(vals, [i] * len(vals), color=green, zorder=3)
        ax.set_yticks(
            range(len(CONFIG.oat)),
            ["Kill ceiling", "Mutation", "Resistant kill", "Initial resistance", "Log scale σ"],
        )
        ax.axvline(r["effects"][key], color=gray, ls="--")
        ax.set_title(title)
        ax.scatter([g[key] for g in grid if g["kind"] == "corner"], [5] * 16, c=pink, s=16)
        ax.set_yticks(
            [*range(6)],
            [
                "Kill ceiling",
                "Mutation",
                "Resistant kill",
                "Initial resistance",
                "Log scale σ",
                "Joint corners",
            ],
        )
    _save(fig, out_dir, "fixed_sensitivity_grid")

    fig, (ax,) = panel(1, 8, 7)
    influence = sorted(r["lolo_influence"]["rows"], key=lambda d: d["delta_psi"])
    vals = np.array([d["delta_psi"] for d in influence])
    ax.barh([d["line"] for d in influence], vals, color=np.where(vals > 0, blue, pink))
    ax.axvline(0, color=gray, lw=0.8)
    ax.tick_params(axis="y", labelsize=8)
    ax.set_title("BRCA-29  |  Change after leaving one line out")
    ax.set_xlabel("Refitted ψ minus full-cohort ψ")
    _save(fig, out_dir, "lolo_influence")

    fig, axs = panel(3, 12, 3.7)
    diag = r["residual_diagnostics"]
    q = diag["qq"]
    axs[0].scatter(q["theoretical"], q["observed"], s=4, color=blue)
    a = np.array([-3, 3])
    axs[0].plot(a, a * np.std(q["observed"]) + np.mean(q["observed"]), color=gray, ls="--")
    axs[0].set(title="Normal Q-Q", xlabel="Normal quantile", ylabel="Log residual")
    pts = r["trajectories"]
    axs[1].scatter(
        [d["predicted_mm3"] for d in pts],
        [abs(d["weighted_log_residual"]) * CONFIG.sigma_log for d in pts],
        c=green,
        alpha=0.35,
        s=5,
    )
    axs[1].set(
        title="Error magnitude",
        xlabel="Predicted volume (mm³)",
        ylabel="Absolute log residual",
        xscale="log",
    )
    axs[2].hist([d["lag1"] for d in diag["trajectories"]], bins=16, color=blue)
    axs[2].set(title="Serial dependence", xlabel="Within-trajectory lag 1", ylabel="Trajectories")
    _save(fig, out_dir, "residual_diagnostics")

    fig, axs = panel(2)
    base = r["baseline_comparison"]["rows"]
    x = [b["interpolated"]["common_day"]["Bliss"] for b in base]
    y = [b["interpolated"]["common_day"]["HSA"] for b in base]
    for category, color in zip(("CR", "PR", "SD", "PD"), (green, blue, gray, pink), strict=True):
        use = [i for i, b in enumerate(base) if b["mrecist"]["A+B"]["category"] == category]
        axs[0].scatter(np.array(x)[use], np.array(y)[use], color=color, label=category)
    axs[0].legend(frameon=False, ncol=2, fontsize=8)
    axs[0].axhline(0, color=gray, ls=":")
    axs[0].set(
        title="BRCA-29  |  Response category",
        xlabel="Bliss excess at overlap end",
        ylabel="HSA excess",
    )
    axs[1].scatter(x, [b["ode_sse"] for b in base], color=blue)
    axs[1].set(
        title="Line contribution to error",
        xlabel="Bliss excess at overlap end",
        ylabel="ODE log SSE",
    )
    for ax in axs:
        ax.axvline(0, color=gray, ls=":")
    _save(fig, out_dir, "baseline_comparison")

    fig, axs = panel(2)
    positions = np.arange(len(rows))
    for ax, key, alt, title in zip(
        axs,
        ("psi", "Bliss"),
        ("equal", "HSA"),
        ("Logistic interaction", "Positive excess, exact day"),
        strict=True,
    ):
        ax.bar(
            positions - 0.18,
            [v[key] for v in rows],
            width=0.36,
            label="α = 0.6" if key == "psi" else key,
            color=blue,
        )
        ax.bar(
            positions + 0.18,
            [v[alt] for v in rows],
            width=0.36,
            label="α = 1" if key == "psi" else alt,
            color=green,
        )
        ax.set_xticks(positions, labels)
        ax.set_title(title)
        ax.set_ylabel("ψ" if key == "psi" else "Proportion")
        ax.legend(frameon=False, fontsize=9)
        ax.axhline(0, color=gray, lw=0.8)
    _save(fig, out_dir, "cohort_comparison")

    power = r["power_analysis"]
    fig, axs = panel(3, 11, 3.8)
    for ax, key, psi, title in zip(
        axs,
        ("mle", "fixed", "mle"),
        (r["effects"]["psi"], 0, 0),
        ("Power · fitted ψ, MLE σ", "FPR · fixed σ", "FPR · MLE σ"),
        strict=True,
    ):
        matrix = np.array([v[key] for v in power["rows"] if v["psi_true"] == psi]).reshape(
            len(CONFIG.power_lines), -1
        )
        ax.imshow(matrix, vmin=0, vmax=1, cmap="Blues", aspect="auto")
        ax.set_xticks(range(len(CONFIG.power_mice)), CONFIG.power_mice)
        ax.set_yticks(range(len(CONFIG.power_lines)), CONFIG.power_lines)
        ax.set(title=title, xlabel="Mice per arm", ylabel="PDX lines")
        for (i, j), v in np.ndenumerate(matrix):
            ax.text(
                j, i, f"{v:.0%}", color="white" if v > 0.55 else "#163352", ha="center", va="center"
            )
    fig.supxlabel(
        f"{power['requested_per_cell']} experiments per cell. Conditional estimates with wide Monte Carlo uncertainty.",
        fontsize=9,
    )
    _save(fig, out_dir, "power_matrix")
