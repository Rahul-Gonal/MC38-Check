#!/usr/bin/env python3
"""Select a balanced, reproducible pilot panel from data/pilot_eligible_manifest.csv."""

from __future__ import annotations

import csv
from pathlib import Path

import httpx

DATA_DIR = Path(__file__).resolve().parents[1] / "data"
ELIGIBLE_CSV = DATA_DIR / "pilot_eligible_manifest.csv"
PILOT_CSV = DATA_DIR / "pilot_panel.csv"
ENA_FILEREPORT = "https://www.ebi.ac.uk/ena/portal/api/filereport"


def has_ena_fastq(client: httpx.Client, acc: str) -> bool:
    try:
        r = client.get(
            ENA_FILEREPORT,
            params={"accession": acc, "result": "read_run", "fields": "run_accession,fastq_ftp", "format": "json"},
            timeout=15.0,
        )
        if r.status_code != 200 or not r.text.strip():
            return False
        d = r.json()
        return bool(d and d[0].get("fastq_ftp"))
    except Exception:
        return False


def main() -> int:
    with ELIGIBLE_CSV.open("r", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
        fieldnames = list(rows[0].keys())

    selected: list[dict[str, str]] = []

    # 1. All 9 runs from PRJNA698537 (Fourth tumor Study 1)
    s1 = sorted([r for r in rows if r["bioproject"] == "PRJNA698537"], key=lambda r: r["run_accession"])
    selected.extend(s1)

    # 2. 5 Vehicle tumor-only runs from PRJNA1378553 (Fourth tumor Study 2)
    s2 = sorted(
        [
            r
            for r in rows
            if r["bioproject"] == "PRJNA1378553"
            and "vehicle" in (r.get("treatment", "") + " " + r.get("sample_title", "")).lower()
        ],
        key=lambda r: r["run_accession"],
    )[:5]
    selected.extend(s2)

    # 3. All 3 CC531 DMH rat control runs
    cc531 = sorted([r for r in rows if r["cohort_role"] == "cc531_dmh_control"], key=lambda r: r["run_accession"])
    selected.extend(cc531)

    # 4. Stratified sample of 28 distinct BioProjects from mc38_2024_2026_cohort
    # Prefer bulk MC38 tumor/cell-line PAIRED RNA-Seq with >= 15M spots and control/WT/NC title
    cohort = [r for r in rows if r["cohort_role"] == "mc38_2024_2026_cohort"]
    by_bp: dict[str, list[dict[str, str]]] = {}
    for r in cohort:
        spots = int(r["spots"]) if r["spots"].isdigit() else 0
        if spots < 15_000_000:
            continue
        by_bp.setdefault(r["bioproject"], []).append(r)

    def score_run(r: dict[str, str]) -> tuple[int, int, int, int]:
        title = (r.get("sample_title", "") + " " + r.get("tissue", "") + " " + r.get("cell_line", "")).lower()
        is_paired = 1 if r.get("library_layout") == "PAIRED" else 0
        is_ctrl = 1 if any(k in title for k in ("ctrl", "control", "wt", "vehicle", "pbs", "nc", "mock", "parental", "scramble")) else 0
        has_mc38 = 1 if ("mc38" in title or "mc-38" in title) else 0
        spots = int(r["spots"]) if r["spots"].isdigit() else 0
        return (is_paired, has_mc38, is_ctrl, spots)

    candidates: list[dict[str, str]] = []
    for bp in sorted(by_bp.keys()):
        best = max(by_bp[bp], key=score_run)
        if best.get("library_layout") == "PAIRED":
            candidates.append(best)

    # Pick 28 ENA-available BioProjects spread across sorted BioProjects
    target_n = 28
    chosen_cohort: list[dict[str, str]] = []
    with httpx.Client(timeout=15.0) as client:
        # Spread candidates first, then backfill if any lack ENA
        ordered_indices: list[int] = []
        if candidates:
            step = len(candidates) / target_n
            primary = [int(i * step) for i in range(target_n) if int(i * step) < len(candidates)]
            seen_idx = set(primary)
            rest = [i for i in range(len(candidates)) if i not in seen_idx]
            ordered_indices = primary + rest
        for idx in ordered_indices:
            if len(chosen_cohort) >= target_n:
                break
            cand = candidates[idx]
            if has_ena_fastq(client, cand["run_accession"]):
                chosen_cohort.append(cand)

    selected.extend(chosen_cohort)

    with PILOT_CSV.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames)
        w.writeheader()
        w.writerows(selected)

    print(
        f"Pilot panel written: {len(selected)} runs "
        f"(study1={len(s1)}, study2={len(s2)}, cc531={len(cc531)}, cohort_2024_2026={len(chosen_cohort)}) "
        f"-> {PILOT_CSV}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
