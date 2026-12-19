#!/usr/bin/env python3
"""Run bin/kmer_index (expression + seed markers) and bin/transcript_pileup
across all bounded FASTQ slices in data/slices/."""

from __future__ import annotations

import csv
import gzip
import json
import subprocess
import sys
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
BIN_KMER = ROOT / "bin" / "kmer_index"
BIN_PILEUP = ROOT / "bin" / "transcript_pileup"
DATA_DIR = ROOT / "data"

sys.path.insert(0, str(Path(__file__).resolve().parent))
import mc38_check  # noqa: E402


def run_pileup_gz(fastq_gz: Path, ref_fa: Path, min_depth: int = 2, min_alt: int = 2) -> list[dict[str, Any]]:
    proc_gz = subprocess.Popen(["gzip", "-dc", str(fastq_gz)], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
    proc_pu = subprocess.run(
        [
            str(BIN_PILEUP),
            "--ref",
            str(ref_fa),
            "--reads",
            "-",
            "--min-depth",
            str(min_depth),
            "--min-alt",
            str(min_alt),
        ],
        stdin=proc_gz.stdout,
        capture_output=True,
        text=True,
        check=True,
    )
    if proc_gz.stdout is not None:
        proc_gz.stdout.close()
    proc_gz.wait()

    variants: list[dict[str, Any]] = []
    lines = proc_pu.stdout.strip().splitlines()
    if len(lines) <= 1:
        return variants
    hdr = lines[0].split("\t")
    for line in lines[1:]:
        parts = line.split("\t")
        if len(parts) != len(hdr):
            continue
        rec = dict(zip(hdr, parts))
        tx_parts = rec["transcript"].split("|")
        variants.append(
            {
                "gene": tx_parts[0],
                "accession": tx_parts[1] if len(tx_parts) > 1 else "",
                "panel_group": tx_parts[2] if len(tx_parts) > 2 else "",
                "pos_1based": int(rec["pos_1based"]),
                "ref": rec["ref"],
                "alt": rec["alt"],
                "depth": int(rec["depth"]),
                "alt_count": int(rec["alt_count"]),
                "vaf": float(rec["vaf"]),
            }
        )
    return variants


def main() -> int:
    pilot_rows = list(csv.DictReader((DATA_DIR / "pilot_panel.csv").open("r", encoding="utf-8")))
    slices_dir = DATA_DIR / "slices"
    mouse_ref = DATA_DIR / "refseq_expanded_mrna.fa"
    rat_ref = DATA_DIR / "rat_cc531_refseq_mrna.fa"
    expr_tsv = DATA_DIR / "expression_panel_kmers.tsv"
    seed_tsv = DATA_DIR / "tumor_markers_seed.tsv"

    all_results: list[dict[str, Any]] = []
    for idx, row in enumerate(pilot_rows, 1):
        acc = row["run_accession"]
        fq_gz = slices_dir / f"{acc}_slice.fastq.gz"
        if not fq_gz.exists():
            print(f"[{idx:2d}/{len(pilot_rows)}] {acc}: MISSING SLICE", file=sys.stderr)
            continue

        is_rat = row["cohort_role"] == "cc531_dmh_control"
        ref_fa = rat_ref if is_rat else mouse_ref

        seed_raw = mc38_check.stream_input_to_kmer_index(str(fq_gz), seed_tsv, k=27, min_hits=1, max_reads=1_000_000)
        expr_raw = mc38_check.stream_input_to_kmer_index(str(fq_gz), expr_tsv, k=27, min_hits=1, max_reads=1_000_000)
        expr_summary = mc38_check.compute_expression_summary(expr_raw)
        variants = run_pileup_gz(fq_gz, ref_fa, min_depth=2, min_alt=2)

        seed_hits = {m["marker_id"]: m["kmer_hits"] for m in seed_raw.get("markers", []) if m["kmer_hits"] > 0}
        print(
            f"[{idx:2d}/{len(pilot_rows)}] {acc} ({row['bioproject']}, {row['cohort_role']}): "
            f"reads={seed_raw['reads_scanned']} hk_hits={expr_summary['housekeeping_total_hits']} "
            f"vars={len(variants)} seed_hits={seed_hits}",
            file=sys.stderr,
            flush=True,
        )
        all_results.append(
            {
                "run_accession": acc,
                "bioproject": row["bioproject"],
                "cohort_role": row["cohort_role"],
                "sample_title": row["sample_title"],
                "reads_scanned": seed_raw["reads_scanned"],
                "kmers_scanned": seed_raw["kmers_scanned"],
                "seed_hits": {m["marker_id"]: m["kmer_hits"] for m in seed_raw.get("markers", [])},
                "expression": expr_summary,
                "variants": variants,
            }
        )

    out_path = DATA_DIR / "pilot_pileups_and_expr.json"
    out_path.write_text(json.dumps(all_results, indent=2), encoding="utf-8")
    print(f"[write] {out_path} ({len(all_results)} runs)", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
