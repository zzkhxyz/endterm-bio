"""Download and select real PDX tumor-volume trajectories."""

from __future__ import annotations

import argparse
import hashlib
import json
import logging
import re
from time import perf_counter
import numpy as np
from scipy.stats import kruskal
from pdxmodel.provenance import provenance
import urllib.request
from collections import Counter
from pathlib import Path

import pandas as pd

LOGGER = logging.getLogger(__name__)
ANALYSIS_ROOT = Path(__file__).resolve().parents[2]
SOURCE_URL = (
    "https://static-content.springer.com/esm/art%3A10.1038%2Fnm.3954/"
    "MediaObjects/41591_2015_BFnm3954_MOESM10_ESM.xlsx"
)
SOURCE_SHA256 = "c4b9a6903a4d1f76e3ddca4199039776d56bb99970aa5b7abe4f3abd732a0c6d"
RAW_PATH = ANALYSIS_ROOT / "data/raw/gao_2015_supplementary_table_1.xlsx"
CSV_PATH = ANALYSIS_ROOT / "data/processed/pdx_combo.csv"
SELECTION_PATH = ANALYSIS_ROOT / "data/processed/selection.json"
BIOMARKER_PATH = ANALYSIS_ROOT / "data/processed/selected_biomarkers.csv"
SOURCE_COLUMNS = {
    "Model": "pdx_id",
    "Tumor Type": "cancer_type",
    "Treatment": "treatment",
    "Days Post T0": "day",
    "Volume (mm3)": "volume_mm3",
}
MIN_POINTS = 6
MAX_LINES = 10


def sha256(path: Path) -> str:
    """Calculate a file digest without loading the whole file into memory."""
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def download_source(path: Path = RAW_PATH) -> Path:
    """Download the official, unmodified Nature supplementary workbook."""
    if path.exists():
        if sha256(path) != SOURCE_SHA256:
            raise ValueError(f"Existing source file has unexpected SHA-256: {path}")
        LOGGER.info("Using verified source file: %s", path)
        return path

    path.parent.mkdir(parents=True, exist_ok=True)
    partial = path.with_suffix(".xlsx.part")
    LOGGER.info("Downloading %s", SOURCE_URL)
    try:
        with urllib.request.urlopen(SOURCE_URL, timeout=60) as response, partial.open("wb") as out:
            for chunk in iter(lambda: response.read(1024 * 1024), b""):
                out.write(chunk)
        if sha256(partial) != SOURCE_SHA256:
            raise ValueError("Downloaded source failed SHA-256 verification")
        partial.replace(path)
    finally:
        partial.unlink(missing_ok=True)
    return path


def load_source(path: Path) -> pd.DataFrame:
    """Read original measurements and preserve the stated mm³ units."""
    data = pd.read_excel(path, sheet_name="PCT raw data", engine="openpyxl")
    missing = set(SOURCE_COLUMNS) - set(data.columns)
    if missing:
        raise ValueError(f"Source workbook is missing columns: {sorted(missing)}")
    data = data.rename(columns=SOURCE_COLUMNS)
    data["day"] = pd.to_numeric(data["day"], errors="coerce")
    data["volume_mm3"] = pd.to_numeric(data["volume_mm3"], errors="coerce")
    return data[list(SOURCE_COLUMNS.values())]


def rank_combinations(
    groups: dict[tuple[str, str, str], pd.DataFrame],
) -> list[dict[str, object]]:
    """Rank all two-drug combinations by complete control/A/B/A+B quartets."""
    treatments = {key[2] for key in groups}
    rankings: list[dict[str, object]] = []
    for combo in sorted(t for t in treatments if " + " in t):
        agents = combo.split(" + ")
        if len(agents) != 2 or any(agent not in treatments for agent in agents):
            continue
        complete = [
            (pdx_id, cancer)
            for pdx_id, cancer, treatment in groups
            if treatment == combo
            and all((pdx_id, cancer, arm) in groups for arm in ("untreated", *agents))
        ]
        by_cancer = dict(sorted(Counter(cancer for _, cancer in complete).items()))
        rankings.append(
            {
                "combination": combo,
                "agents": agents,
                "quartets": len(complete),
                "by_cancer": by_cancer,
            }
        )
    return sorted(rankings, key=lambda item: (-int(item["quartets"]), str(item["combination"])))


GENES = ("PIK3CA", "PTEN", "AKT1", "AKT2", "AKT3", "MTOR", "ERBB2", "ERBB3", "PIK3R1")
COMBO = "BYL719 + LJM716"
HIGHLIGHTS = ("X-3077", "X-3078", "X-1828")
REASONS = (
    "missing_identity",
    "missing_day_or_volume",
    "nonpositive_volume",
    "duplicate_day",
    "no_day_zero",
    "too_short",
)


def volume_flags(volumes):
    v = np.asarray(volumes, dtype=float)
    return dict(zero=bool((v == 0).any()), negative=bool((v < 0).any()))


def nonpositive_audit(entries, labels, statuses):
    records = []
    for (line, tumor, arm), (part, errors) in entries.items():
        if "nonpositive_volume" not in errors:
            continue
        records.append(
            dict(
                line=line,
                tumor=tumor,
                arm=labels.get(arm, "other"),
                **volume_flags(part.volume_mm3),
                zero_points=int((part.volume_mm3 == 0).sum()),
                negative_points=int((part.volume_mm3 < 0).sum()),
            )
        )

    def count(rows):
        return dict(
            series=len(rows),
            **{
                k: sum(r[k] for r in rows)
                for k in ("zero", "negative", "zero_points", "negative_points")
            },
        )

    def split(rows):
        return {a: count([r for r in rows if r["arm"] == a]) for a in (*labels.values(), "other")}

    dropped = [
        r
        for r in records
        if r["arm"] != "other" and statuses.get((r["line"], r["tumor"])) == "nonpositive_volume"
    ]
    return {
        "global": count(records),
        "global_by_arm": split(records),
        "excluded_quartets": len({r["line"] for r in dropped}),
        "excluded_by_arm": split(dropped),
        "excluded_series": dropped,
    }


def failures(group):
    day = group.day
    flags = (
        group[["pdx_id", "cancer_type", "treatment"]].isna().any().any(),
        day.isna().any() or group.volume_mm3.isna().any(),
        (group.volume_mm3 <= 0).any(),
        day.duplicated().any(),
        day.min() != 0,
        len(group) < MIN_POINTS,
    )
    return [reason for reason, flag in zip(REASONS, flags, strict=True) if flag]


def series_inventory(data):
    return {
        key: (part.sort_values("day").reset_index(drop=True), failures(part))
        for key, part in data.groupby(["pdx_id", "cancer_type", "treatment"], dropna=False)
    }


def eligible_groups(data):
    return {k: g for k, (g, errors) in series_inventory(data).items() if not errors}


def distribution(values):
    values = np.asarray(values, dtype=float)
    return dict(
        n=len(values),
        median=float(np.median(values)),
        values=values.tolist(),
        quartiles=np.percentile(values, [25, 75]).tolist(),
    )


def quality(selected):
    groups = selected.groupby(["treatment", "pdx_id"])
    v0 = groups.volume_mm3.first()
    last = groups.day.max()
    arms = sorted(selected.treatment.unique())
    p = None if v0.nunique() == 1 else kruskal(*(v0[a] for a in arms)).pvalue
    window = {}
    for line, part in selected.groupby("pdx_id"):
        common = set.intersection(*(set(g.day) for _, g in part.groupby("treatment")))
        t = float(max(common))
        window[line] = dict(
            last_common_day=t,
            points=int((part.day <= t).sum()),
            overlap_end=float(last.xs(line, level=1).min()),
        )
    return dict(
        baseline={a: distribution(v0[a]) for a in arms},
        kruskal_p=p,
        last_day={a: distribution(last[a]) for a in arms},
        common_window=window,
        points_in_common_window=sum(x["points"] for x in window.values()),
    )


def prepare_data(
    data,
    cancer="BRCA",
    max_lines=MAX_LINES,
    combination=COMBO,
    *,
    inventory=None,
    min_points=MIN_POINTS,
):
    """First failure by series and by candidate line, without conditioning on response."""
    if max_lines is not None and max_lines < 1:
        raise ValueError("max_lines must be positive")
    agents = combination.split(" + ")
    if len(agents) != 2 or len(set(agents + ["untreated"])) != 3:
        raise ValueError("Expected two distinct drugs separated by ' + '")
    labels = dict(
        zip(["untreated", *agents, combination], ["control", "A", "B", "A+B"], strict=True)
    )
    entries = series_inventory(data) if inventory is None else inventory
    if min_points == 4:
        entries = {
            key: (g, [e for e in errors if e != "too_short" or len(g) < 4])
            for key, (g, errors) in entries.items()
        }
    elif min_points != MIN_POINTS:
        raise ValueError("Only prespecified thresholds allowed")
    groups = {k: g for k, (g, errors) in entries.items() if not errors}

    def scope(t):
        return cancer == "ALL" or t == cancer

    candidates = sorted({(line, t) for line, t, arm in entries if scope(t) and arm == combination})

    def audit(key, skip=None):
        records = [entries.get((*key, arm)) for arm in labels]
        for reason in REASONS:
            for record in records:
                if record and reason in record[1]:
                    if reason == skip and (reason != "too_short" or len(record[0]) >= 4):
                        continue
                    return reason
        return "incomplete_quartet" if None in records else "eligible"

    statuses = {key: audit(key) for key in candidates}

    def order(key):
        frames = [groups[(*key, a)] for a in labels]
        return -min(map(len, frames)), -min(g.day.max() for g in frames), key

    eligible = sorted((k for k, v in statuses.items() if v == "eligible"), key=order)
    chosen = eligible[:max_lines]
    if not chosen:
        raise ValueError("No eligible quartets")
    lines = [line for line, _ in chosen]
    if len(set(lines)) != len(lines):
        raise ValueError("PDX identifiers must be unique across tumors")
    selected = pd.concat(
        [
            groups[(*key, arm)].assign(treatment=label)
            for key in chosen
            for arm, label in labels.items()
        ],
        ignore_index=True,
    )
    selected = selected.sort_values(["pdx_id", "treatment", "day"]).reset_index(drop=True)

    def counts(rejected):
        c = Counter(rejected)
        return {r: c[r] for r in REASONS}

    funnel = dict(
        raw_rows=len(data),
        all_series=len(entries),
        series_removed=counts(err[0] for _, err in entries.values() if err),
        eligible_series=len(groups),
        candidate_definition="Observed combination arm in requested cancer",
        candidate_quartets=len(candidates),
        quartets_removed={
            **counts(statuses.values()),
            "incomplete_quartet": list(statuses.values()).count("incomplete_quartet"),
        },
        complete_quartets=len(eligible),
        excluded_by_limit=len(eligible) - len(lines),
        extra_without_day_zero=sum(audit(k, "no_day_zero") == "eligible" for k in candidates)
        - len(eligible),
        extra_min_four=sum(audit(k, "too_short") == "eligible" for k in candidates) - len(eligible),
    )
    highlights = {}
    for line in HIGHLIGHTS:
        tumors = sorted({t for i, t, _ in entries if i == line})
        status = next(
            (v for (i, t), v in statuses.items() if i == line),
            "absent"
            if not tumors
            else "outside_cancer"
            if not any(map(scope, tumors))
            else "missing_combination",
        )
        if status == "eligible":
            status = "selected" if line in lines else "coverage_limit"
        windows = {}
        slopes = {}
        for arm, g in selected[(selected.pdx_id == line) & (selected.day > 40)].groupby(
            "treatment"
        ):
            windows[arm] = [float(g.day.min()), float(g.day.max()), len(g)]
            slopes[arm] = float(np.polyfit(g.day, g.volume_mm3, 1)[0]) if len(g) >= 2 else None
        highlights[line] = dict(
            in_source=bool(tumors),
            tumors=tumors,
            status=status,
            slope_windows_min_max_n=windows,
            slopes_after_day_40_mm3_per_day=slopes,
        )
    return selected, dict(
        source_url=SOURCE_URL,
        source_doi="10.1038/nm.3954",
        source_sha256=SOURCE_SHA256,
        source_rows=len(data),
        combination=combination,
        treatment_labels=labels,
        cancer_type=cancer,
        selection_rule="Rank complete quartets by minimum arm size, minimum last day, ID",
        eligible_quartets_in_cancer=len(eligible),
        selected_pdx_ids=lines,
        selected_lines=len(lines),
        selected_mouse_trajectories=4 * len(lines),
        selected_measurements=len(selected),
        candidate_rankings=rank_combinations(groups),
        units={"day": "days", "volume_mm3": "mm^3"},
        funnel=funnel,
        highlight_lines=highlights,
        min_points=min_points,
        data_quality_audit={
            **quality(selected),
            "nonpositive": nonpositive_audit(entries, labels, statuses),
        },
    )


def biomarker_counts(frame, lines):
    result = {}
    for gene in GENES:
        records = frame[frame.gene == gene]
        altered = set(records.loc[records.category.notna(), "pdx_id"]) & set(lines)
        result[gene] = dict(
            n_altered=len(altered),
            n_profiled=len(altered),
            n_missing=len(lines) - len(altered),
            n_confirmed_wild_type=0,
        )
    return result


def extract_selected_biomarkers(path: Path, pdx_ids: list[str]) -> pd.DataFrame:
    """Extract selected pathway alterations; missing records are not wild-type calls."""
    annotations = pd.read_excel(path, sheet_name="pdxe_mut_and_cn2", engine="openpyxl")
    required = {"Sample", "Gene", "Category", "Details"}
    if not required.issubset(annotations.columns):
        raise ValueError(
            f"Biomarker sheet is missing {sorted(required - set(annotations.columns))}"
        )
    pathway_genes = GENES
    selected = annotations.loc[
        annotations["Sample"].isin(pdx_ids) & annotations["Gene"].isin(pathway_genes),
        ["Sample", "Gene", "Category", "Details"],
    ].copy()
    selected.columns = ["pdx_id", "gene", "category", "details"]
    return selected.sort_values(["pdx_id", "gene", "category"]).reset_index(drop=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path)
    parser.add_argument("--cancer", choices=("BRCA", "GC", "ALL"))
    parser.add_argument("--max-lines", type=int)
    parser.add_argument("--combination", default=COMBO)
    parser.add_argument("--output-tag")
    parser.add_argument("--min-points", type=int, choices=(4, MIN_POINTS), default=MIN_POINTS)
    parser.add_argument("--standard-cohorts", action="store_true")
    args = parser.parse_args()
    started = perf_counter()
    path = download_source(args.source or RAW_PATH)
    data = load_source(path)
    inventory = series_inventory(data)
    if args.standard_cohorts:
        jobs = [
            ("BRCA", MAX_LINES, "brca10"),
            ("BRCA", None, "brca29"),
            ("GC", None, "gc23"),
            ("ALL", None, "all52"),
            ("BRCA", None, "brca37"),
            ("GC", None, "gc25"),
        ]
    elif (
        args.min_points != MIN_POINTS
        or args.cancer
        or args.output_tag
        or args.max_lines
        or args.combination != COMBO
    ):
        jobs = [
            (
                args.cancer or "BRCA",
                args.max_lines,
                args.output_tag or (args.cancer or "BRCA").lower(),
            )
        ]
    else:
        jobs = [("BRCA", MAX_LINES, None)]
    annotations = extract_selected_biomarkers(path, data.pdx_id.unique().tolist())
    for cancer, limit, tag in jobs:
        if tag is not None and not re.fullmatch("[a-zA-Z0-9_-]+", tag):
            parser.error("Invalid output tag")
        threshold = (
            (4 if tag in ("brca37", "gc25") else MIN_POINTS)
            if args.standard_cohorts
            else args.min_points
        )
        selected, meta = prepare_data(
            data, cancer, limit, args.combination, inventory=inventory, min_points=threshold
        )
        root = CSV_PATH.parent / (tag or "")
        root.mkdir(parents=True, exist_ok=True)
        selected.to_csv(root / CSV_PATH.name, index=False, float_format="%.6f")
        ids = meta["selected_pdx_ids"]
        bio = annotations[annotations.pdx_id.isin(ids)]
        bio.to_csv(root / BIOMARKER_PATH.name, index=False)
        meta["biomarkers"] = biomarker_counts(bio, ids)
        meta["biomarker_note"] = (
            "Alteration records only. No explicit negative profiles. Missing calls are unknown."
        )
        meta["provenance"] = provenance(tag or "brca10", SOURCE_SHA256, started)
        (root / SELECTION_PATH.name).write_text(
            json.dumps(meta, indent=2, allow_nan=False) + "\n", encoding="utf-8"
        )
        print(tag, len(ids), len(selected), bio.category.value_counts().to_dict())


if __name__ == "__main__":
    main()
