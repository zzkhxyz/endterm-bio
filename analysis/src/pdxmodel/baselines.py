"""Line-level log excesses. A positive excess favors the combination."""

from collections import Counter

import numpy as np
from scipy.integrate import trapezoid
from scipy.stats import false_discovery_control, spearmanr, wilcoxon

from pdxmodel.config import CONFIG
from pdxmodel.model import ARM_ORDER, solve_cohort


def indices(ell):
    """ell is log(V/V0), or the time average of that log."""
    a, b, ab = ell["A"], ell["B"], ell["A+B"]
    return {"HSA": min(a, b) - ab, "Bliss": a + b - ell["control"] - ab}


def recist(t, y):
    """Gao mRECIST. Running mean includes day zero, minima require day >=10."""
    change = (y / y[0] - 1) * 100
    eligible = t >= 10
    if not eligible.any():
        return dict(category="NE")
    best = float(min(change[eligible]))
    avg = float(min((change.cumsum() / np.arange(1, len(t) + 1))[eligible]))
    category = next(
        (
            k
            for k, a, b in [("CR", -95, -40), ("PR", -50, -20), ("SD", 35, 30)]
            if best < a and avg < b
        ),
        "PD",
    )
    return dict(category=category, BestResponse=best, BestAvgResponse=avg)


def window(arms, end):
    if end <= 0:
        return None
    endpoint, auc, delta = {}, {}, {}
    for arm, (t, y) in arms.items():
        log = np.log(y / y[0])
        earlier = t < end
        value = np.interp(end, t, log)
        endpoint[arm] = value
        auc[arm] = trapezoid(np.r_[log[earlier], value], np.r_[t[earlier], end]) / end
        delta[arm] = float(np.interp(end, t, y) - y[0])
    dc = delta["control"]
    return dict(
        day=float(end),
        common_day=indices(endpoint),
        norm_auc=indices(auc),
        tgi={a: 1 - d / dc if dc else None for a, d in delta.items() if a != "control"},
        delta_volume=delta,
        regression=[a for a, d in delta.items() if d < 0],
        nonpositive_control=dc <= 0,
    )


def summarize(rows, kind, rng):
    valid = [r for r in rows if r[kind] is not None]
    if not valid:
        return {"n": 0}
    result = {"n": len(valid)}
    tests = []
    for name in ("common_day", "norm_auc"):
        result[name] = {}
        for index in ("HSA", "Bliss"):
            x = np.array([r[kind][name][index] for r in valid])
            cost = [r["ode_sse"] for r in valid]
            corr = spearmanr(x, cost).statistic if len(set(cost)) > 1 and len(set(x)) > 1 else None
            med = np.median(rng.choice(x, (2000, len(x))), axis=1)
            stats = dict(
                median=np.median(x),
                iqr=np.quantile(x, [0.25, 0.75]).tolist(),
                ci95=np.quantile(med, [0.025, 0.975]).tolist(),
                positive=int(sum(x > 0)),
                fraction_positive=np.mean(x > 0),
                p=float(wilcoxon(x, alternative="two-sided").pvalue) if np.any(x) else 1.0,
                spearman_ode_sse=corr,
            )
            result[name][index] = stats
            tests.append(stats)
    for s, q in zip(tests, false_discovery_control([s["p"] for s in tests]), strict=True):
        s["q_bh"] = q
    return result


def baselines(c, result):
    from pdxmodel.validation import vector

    law = result["growth_model"]
    pred = solve_cohort(vector(c, result, law), c, law)
    frame = c.frame.assign(cost=np.log(pred / c.observed) ** 2)
    rows = []
    for line, part in frame.groupby("pdx_id", observed=True):
        arms = {
            arm: (g.day.to_numpy(float), g.volume_mm3.to_numpy(float))
            for arm, g in part.groupby("treatment", observed=True)
        }
        exact = max(set.intersection(*(set(t) for t, _ in arms.values())))
        end = min(t[-1] for t, _ in arms.values())
        rows.append(
            dict(
                line=line,
                ode_sse=float(part.cost.sum()),
                exact=window(arms, exact),
                interpolated=window(arms, end),
                mrecist={a: recist(*pair) for a, pair in arms.items()},
            )
        )
    rng = np.random.default_rng(CONFIG.seed)
    return dict(
        rows=rows,
        exact=summarize(rows, "exact", rng),
        interpolated=summarize(rows, "interpolated", rng),
        mrecist={
            arm: dict(Counter(row["mrecist"][arm]["category"] for row in rows)) for arm in ARM_ORDER
        },
        method="Strict shared day > 0. Secondary endpoint at minimum final day with linear interpolation of log ratios and raw TGI volumes separately. BH within four contrasts per window scheme. Full follow-up mRECIST.",
        loewe="Unavailable: single-dose arms cannot identify dose-response curves.",
    )
