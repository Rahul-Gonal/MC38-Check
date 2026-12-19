#!/usr/bin/env python3
"""Fetch bounded FASTQ.gz slices (default 500,000 reads/run) for the 45 pilot runs."""

from __future__ import annotations

import csv
import json
import sys
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from stream_sra_slice import fetch_bounded_fastq_slice  # noqa: E402


def process_one(row: dict[str, str], slices_dir: Path, max_reads: int) -> dict[str, object]:
    acc = row["run_accession"]
    out_path = slices_dir / f"{acc}_slice.fastq.gz"
    if out_path.exists() and out_path.stat().st_size > 1_000_000:
        return {
            "run_accession": acc,
            "cohort_role": row["cohort_role"],
            "bioproject": row["bioproject"],
            "status": "cached",
            "slice_bytes": out_path.stat().st_size,
        }
    try:
        info = fetch_bounded_fastq_slice(acc, out_path, max_reads=max_reads, timeout=25.0, retries=3)
        return {
            "run_accession": acc,
            "cohort_role": row["cohort_role"],
            "bioproject": row["bioproject"],
            "status": "fetched",
            **info,
        }
    except Exception as exc:
        return {
            "run_accession": acc,
            "cohort_role": row["cohort_role"],
            "bioproject": row["bioproject"],
            "status": f"error:{exc}",
        }


def main() -> int:
    root = Path(__file__).resolve().parents[1]
    pilot_csv = root / "data" / "pilot_panel.csv"
    slices_dir = root / "data" / "slices"
    slices_dir.mkdir(parents=True, exist_ok=True)

    rows = list(csv.DictReader(pilot_csv.open("r", encoding="utf-8")))
    results: list[dict[str, object]] = []

    def target_reads(row: dict[str, str]) -> int:
        return 150_000 if row["cohort_role"] != "mc38_2024_2026_cohort" else 100_000

    with ThreadPoolExecutor(max_workers=8) as pool:
        futs = {pool.submit(process_one, r, slices_dir, target_reads(r)): r["run_accession"] for r in rows}
        for idx, fut in enumerate(as_completed(futs), 1):
            res = fut.result()
            results.append(res)
            print(
                f"[{idx:2d}/{len(rows)}] {res['run_accession']} ({res['cohort_role']}): {res['status']} "
                f"reads={res.get('reads_written', '?')} bytes={res.get('slice_bytes', 0)}",
                file=sys.stderr,
                flush=True,
            )

    results.sort(key=lambda x: str(x["run_accession"]))
    total_bytes = sum(int(r.get("slice_bytes") or 0) for r in results)
    summary = {
        "total_runs": len(results),
        "anchor_max_reads": 150_000,
        "cohort_max_reads": 100_000,
        "total_slice_mb": round(total_bytes / (1024 * 1024), 2),
        "runs": results,
    }
    (root / "data" / "pilot_slice_log.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"Total slice disk usage: {summary['total_slice_mb']} MB", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
