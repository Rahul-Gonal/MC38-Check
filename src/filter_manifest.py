#!/usr/bin/env python3
"""Filter PRJNA1378553 and 2024-2026 cohort manifests to verified tumor/cell-line runs
and document all excluded non-tumor / sorted-immune accessions."""

from __future__ import annotations

import csv
from pathlib import Path

DATA_DIR = Path(__file__).resolve().parents[1] / "data"
MANIFEST_IN = DATA_DIR / "anchor_manifest.csv"
MANIFEST_TUMOR_OUT = DATA_DIR / "pilot_eligible_manifest.csv"
EXCLUDED_OUT = DATA_DIR / "excluded_non_tumor_runs.csv"

NON_TUMOR_KEYWORDS = (
    "blood",
    "spleen",
    "lymph node",
    "draining lymph",
    "pbmc",
    "bone marrow",
    "bmdm",
    "cd45+",
    "cd45 +",
    "t cell",
    "t-cell",
    "cd8+",
    "cd4+",
    "macrophage",
    "dendritic",
    "nk cell",
    "infiltrating lymphocytes",
    " til ",
    "cd45pos",
    "myeloid",
    "mhcii+",
    "raw264.7",
    "skeletal muscle",
    "tumor-bearing liver",
    "cmt93",
    "ct26",
    "b16",
    "4t1",
    "llc",
    "emt6",
)

STUDY_EXCLUDE_KEYWORDS = (
    "scrna",
    "single cell rna",
    "single-cell rna",
    "antibody capture",
    "cmt93",
)


def classify_exclusion(row: dict[str, str]) -> str | None:
    role = row["cohort_role"]
    if role == "cc531_dmh_control":
        return None
    if role == "fourth_tumor_study1":
        return None
    if role == "fourth_tumor_study2":
        if row["tissue"].strip().lower() != "tumour" or row["cell_line"].strip().upper() != "MC38":
            return f"non_tumor_tissue:{row['tissue'] or 'unknown'}"
        return None

    # mc38_2024_2026_cohort
    if row["library_strategy"] != "RNA-Seq":
        return f"non_rnaseq_strategy:{row['library_strategy']}"
    avg_len = int(row["avg_length"]) if (row.get("avg_length") or "").isdigit() else 0
    if 0 < avg_len < 90:
        return f"short_read_or_10x:{avg_len}bp"
    sample_txt = " ".join(
        [
            row.get("tissue", ""),
            row.get("cell_line", ""),
            row.get("sample_title", ""),
            row.get("sample_name", ""),
        ]
    ).lower()
    for kw in NON_TUMOR_KEYWORDS:
        if kw in sample_txt:
            return f"non_bulk_mc38_keyword:{kw.strip()}"
    study_txt = (row.get("study_title", "") + " " + row.get("sample_title", "")).lower()
    for kw in STUDY_EXCLUDE_KEYWORDS:
        if kw in study_txt:
            return f"non_bulk_study_keyword:{kw.strip()}"
    return None


def main() -> int:
    with MANIFEST_IN.open("r", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
        fieldnames = list(rows[0].keys())

    eligible: list[dict[str, str]] = []
    excluded: list[dict[str, str]] = []
    for r in rows:
        reason = classify_exclusion(r)
        if reason is None:
            eligible.append(r)
        else:
            r_ex = dict(r)
            r_ex["exclude_reason"] = reason
            excluded.append(r_ex)

    with MANIFEST_TUMOR_OUT.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames)
        w.writeheader()
        w.writerows(eligible)

    with EXCLUDED_OUT.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames + ["exclude_reason"])
        w.writeheader()
        w.writerows(excluded)

    print(f"Eligible runs: {len(eligible)} -> {MANIFEST_TUMOR_OUT}")
    print(f"Excluded runs: {len(excluded)} -> {EXCLUDED_OUT}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
