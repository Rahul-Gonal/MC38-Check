#!/usr/bin/env python3
"""mc38-check: Lightweight k-mer classifier & audit CLI for Claude Conjectures #290.

Accepts:
  - Local FASTQ/FASTA (plain or .gz)
  - Stdin stream ('-')
  - SRA/ENA run accession (SRR*/ERR*/DRR*), streaming a bounded read slice via ENA HTTPS
    (or fastq-dump/fasterq-dump if available locally) up to --max-reads (default 1,000,000).
"""

from __future__ import annotations

import argparse
import gzip
import json
import os
import shutil
import statistics
import subprocess
import sys
import tempfile
import zlib
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[1]
BIN_KMER = REPO_ROOT / "bin" / "kmer_index"
DATA_DIR = REPO_ROOT / "data"
DEFAULT_EXPR_PANEL = DATA_DIR / "expression_panel_kmers.tsv"
DEFAULT_TUMOR_MARKERS = DATA_DIR / "tumor_markers_27mer.tsv"
SEED_TUMOR_MARKERS = DATA_DIR / "tumor_markers_seed.tsv"

sys.path.insert(0, str(Path(__file__).resolve().parent))
from stream_sra_slice import get_ena_fastq_urls  # noqa: E402

GROUP_DISPLAY = {
    "Tumor_A": "A",
    "A": "A",
    "Tumor_B": "B",
    "B": "B",
    "Tumor_C": "C",
    "C": "C",
    "Fourth": "Fourth",
    "Fourth_tumor": "Fourth",
}

TUMOR_GROUPS_ORDER = ("A", "B", "C", "Fourth")


def is_sra_accession(target: str) -> bool:
    if target == "-" or Path(target).exists():
        return False
    upper = target.strip().upper()
    return upper.startswith(("SRR", "ERR", "DRR")) and upper[3:].isdigit()


def stream_input_to_kmer_index(
    target: str,
    markers_tsv: Path,
    k: int,
    min_hits: int,
    max_reads: int,
) -> dict[str, Any]:
    """Run bin/kmer_index score on a local file, .gz file, stdin, or bounded SRA stream."""
    cmd = [
        str(BIN_KMER),
        "score",
        "--markers",
        str(markers_tsv),
        "--reads",
        "-",
        "-k",
        str(k),
        "--min-hits",
        str(min_hits),
    ]

    if target == "-":
        # Stream stdin with bounded read cap (assumes FASTQ 4-line or FASTA 2-line)
        proc = subprocess.Popen(cmd, stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        assert proc.stdin is not None
        lines_written = 0
        fmt = None
        reads = 0
        try:
            for raw in sys.stdin.buffer:
                if fmt is None and raw.strip():
                    fmt = ">" if raw.lstrip().startswith(b">") else "@"
                if fmt == "@":
                    if lines_written % 4 == 0 and reads >= max_reads:
                        break
                    proc.stdin.write(raw)
                    lines_written += 1
                    if lines_written % 4 == 0:
                        reads += 1
                else:
                    if raw.startswith(b">"):
                        if reads >= max_reads:
                            break
                        reads += 1
                    proc.stdin.write(raw)
        except BrokenPipeError:
            pass
        finally:
            proc.stdin.close()
        out_bytes, err_bytes = proc.communicate()
        if proc.returncode != 0:
            raise RuntimeError(f"kmer_index failed: {err_bytes.decode('utf-8', 'replace')}")
        return json.loads(out_bytes.decode("utf-8"))

    path = Path(target)
    if path.exists():
        if path.suffix == ".gz":
            proc = subprocess.Popen(cmd, stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
            assert proc.stdin is not None
            reads = 0
            lines_written = 0
            fmt = None
            with gzip.open(path, "rb") as gz:
                try:
                    for raw in gz:
                        if fmt is None and raw.strip():
                            fmt = ">" if raw.lstrip().startswith(b">") else "@"
                        if fmt == "@":
                            if lines_written % 4 == 0 and reads >= max_reads:
                                break
                            proc.stdin.write(raw)
                            lines_written += 1
                            if lines_written % 4 == 0:
                                reads += 1
                        else:
                            if raw.startswith(b">"):
                                if reads >= max_reads:
                                    break
                                reads += 1
                            proc.stdin.write(raw)
                except BrokenPipeError:
                    pass
                finally:
                    proc.stdin.close()
            out_bytes, err_bytes = proc.communicate()
            if proc.returncode != 0:
                raise RuntimeError(f"kmer_index failed: {err_bytes.decode('utf-8', 'replace')}")
            return json.loads(out_bytes.decode("utf-8"))
        else:
            # Plain FASTQ/FASTA: if max_reads is smaller than file, stream bounded prefix via stdin
            proc = subprocess.Popen(cmd, stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
            assert proc.stdin is not None
            reads = 0
            lines_written = 0
            fmt = None
            with path.open("rb") as fh:
                try:
                    for raw in fh:
                        if fmt is None and raw.strip():
                            fmt = ">" if raw.lstrip().startswith(b">") else "@"
                        if fmt == "@":
                            if lines_written % 4 == 0 and reads >= max_reads:
                                break
                            proc.stdin.write(raw)
                            lines_written += 1
                            if lines_written % 4 == 0:
                                reads += 1
                        else:
                            if raw.startswith(b">"):
                                if reads >= max_reads:
                                    break
                                reads += 1
                            proc.stdin.write(raw)
                except BrokenPipeError:
                    pass
                finally:
                    proc.stdin.close()
            out_bytes, err_bytes = proc.communicate()
            if proc.returncode != 0:
                raise RuntimeError(f"kmer_index failed: {err_bytes.decode('utf-8', 'replace')}")
            return json.loads(out_bytes.decode("utf-8"))

    # SRA/ENA accession: stream bounded slice via ENA HTTPS (or fastq-dump fallback)
    if is_sra_accession(target):
        urls = get_ena_fastq_urls(target)
        if urls:
            import httpx

            proc = subprocess.Popen(cmd, stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
            assert proc.stdin is not None
            dec = zlib.decompressobj(16 + zlib.MAX_WBITS)
            buf = b""
            reads = 0
            lines_in_rec = 0
            try:
                with httpx.stream("GET", urls[0], timeout=90.0, follow_redirects=True) as resp:
                    resp.raise_for_status()
                    for chunk in resp.iter_bytes(131072):
                        buf += dec.decompress(chunk)
                        while True:
                            nl = buf.find(b"\n")
                            if nl < 0:
                                break
                            line = buf[: nl + 1]
                            buf = buf[nl + 1 :]
                            proc.stdin.write(line)
                            lines_in_rec += 1
                            if lines_in_rec == 4:
                                lines_in_rec = 0
                                reads += 1
                                if reads >= max_reads:
                                    break
                        if reads >= max_reads:
                            break
            finally:
                proc.stdin.close()
            out_bytes, err_bytes = proc.communicate()
            if proc.returncode != 0:
                raise RuntimeError(f"kmer_index failed: {err_bytes.decode('utf-8', 'replace')}")
            return json.loads(out_bytes.decode("utf-8"))

        # Fallback to fasterq-dump / fastq-dump if installed locally
        fq_dump = shutil.which("fastq-dump")
        if fq_dump:
            with tempfile.TemporaryDirectory() as td:
                subprocess.run(
                    [fq_dump, "-X", str(max_reads), "--split-spot", "-Z", target],
                    check=True,
                    capture_output=True,
                )
        raise RuntimeError(f"SRA accession {target} has no ENA FASTQ URL and fastq-dump is not installed.")

    raise FileNotFoundError(f"Input file or SRA accession not found: {target}")


def compute_expression_summary(expr_raw: dict[str, Any]) -> dict[str, Any]:
    """Normalize expression panel hits by probe count, scanned k-mers, and housekeeping median."""
    kmers_scanned = max(1, int(expr_raw.get("kmers_scanned", 0)))
    groups = expr_raw.get("groups", {})

    gene_scores: dict[str, dict[str, Any]] = {}
    category_kpm: dict[str, list[float]] = {
        "intestinal_epithelial": [],
        "housekeeping": [],
        "mesenchymal_sarcoma": [],
    }

    for grp_key, gstats in groups.items():
        if ":" not in grp_key:
            continue
        cat, gene = grp_key.split(":", 1)
        probes = max(1, int(gstats.get("total_markers", 1)))
        hits = int(gstats.get("kmer_hits", 0))
        det = int(gstats.get("detected_markers", 0))
        # KPM: hits per 100 probes per million scanned k-mers
        kpm = (hits / probes) * (1_000_000.0 / kmers_scanned) * 100.0
        gene_scores[gene] = {
            "category": cat,
            "probes": probes,
            "detected_probes": det,
            "raw_hits": hits,
            "kpm": round(kpm, 4),
        }
        if cat in category_kpm:
            category_kpm[cat].append(kpm)

    hk_kpms = category_kpm["housekeeping"]
    hk_median = statistics.median(hk_kpms) if hk_kpms else 0.0
    hk_mean = statistics.mean(hk_kpms) if hk_kpms else 0.0
    hk_total_hits = sum(
        g["raw_hits"] for g in gene_scores.values() if g["category"] == "housekeeping"
    )

    for gene, gdata in gene_scores.items():
        gdata["hk_ratio"] = round(gdata["kpm"] / hk_median, 4) if hk_median > 0 else 0.0

    def cat_agg(cat: str) -> dict[str, Any]:
        vals = category_kpm[cat]
        raw = sum(g["raw_hits"] for g in gene_scores.values() if g["category"] == cat)
        det_genes = sum(1 for g in gene_scores.values() if g["category"] == cat and g["detected_probes"] >= 1)
        mean_kpm = statistics.mean(vals) if vals else 0.0
        median_kpm = statistics.median(vals) if vals else 0.0
        return {
            "gene_count": len(vals),
            "genes_detected": det_genes,
            "raw_kmer_hits": raw,
            "mean_kpm": round(mean_kpm, 4),
            "median_kpm": round(median_kpm, 4),
            "mean_hk_ratio": round(mean_kpm / hk_median, 4) if hk_median > 0 else 0.0,
            "median_hk_ratio": round(median_kpm / hk_median, 4) if hk_median > 0 else 0.0,
        }

    intest = cat_agg("intestinal_epithelial")
    mesench = cat_agg("mesenchymal_sarcoma")
    hk = cat_agg("housekeeping")
    im_ratio = (
        round(intest["mean_kpm"] / mesench["mean_kpm"], 4)
        if mesench["mean_kpm"] > 0
        else (float("inf") if intest["mean_kpm"] > 0 else 0.0)
    )

    return {
        "housekeeping_total_hits": hk_total_hits,
        "housekeeping_median_kpm": round(hk_median, 4),
        "housekeeping_mean_kpm": round(hk_mean, 4),
        "categories": {
            "intestinal_epithelial": intest,
            "housekeeping": hk,
            "mesenchymal_sarcoma": mesench,
        },
        "intestinal_to_mesenchymal_ratio": im_ratio if im_ratio != float("inf") else "inf",
        "genes": gene_scores,
    }


def classify_tumor_sample(
    marker_raw: dict[str, Any],
    expr_summary: dict[str, Any] | None,
    min_depth_reads: int = 50_000,
    min_hk_hits: int = 20,
    min_marker_hits: int = 2,
) -> dict[str, Any]:
    """Classify sample into A, B, C, Fourth, Mixed/Contaminated, or Unassigned."""
    reads_scanned = int(marker_raw.get("reads_scanned", 0))
    kmers_scanned = max(1, int(marker_raw.get("kmers_scanned", 0)))
    groups_raw = marker_raw.get("groups", {})

    normalized_groups: dict[str, dict[str, Any]] = {
        g: {
            "total_markers": 0,
            "detected_markers": 0,
            "raw_kmer_hits": 0,
            "raw_read_hits": 0,
            "kpm": 0.0,
            "detected_fraction": 0.0,
        }
        for g in TUMOR_GROUPS_ORDER
    }
    shared_markers: dict[str, dict[str, Any]] = {}

    for grp_name, gstats in groups_raw.items():
        mapped = GROUP_DISPLAY.get(grp_name)
        if mapped in normalized_groups:
            ng = normalized_groups[mapped]
            ng["total_markers"] += int(gstats.get("total_markers", 0))
            ng["detected_markers"] += int(gstats.get("detected_markers", 0))
            ng["raw_kmer_hits"] += int(gstats.get("kmer_hits", 0))
            ng["raw_read_hits"] += int(gstats.get("read_hits", 0))
        else:
            shared_markers[grp_name] = {
                "total_markers": int(gstats.get("total_markers", 0)),
                "detected_markers": int(gstats.get("detected_markers", 0)),
                "raw_kmer_hits": int(gstats.get("kmer_hits", 0)),
                "raw_read_hits": int(gstats.get("read_hits", 0)),
            }

    for g, ng in normalized_groups.items():
        if ng["total_markers"] > 0:
            ng["detected_fraction"] = round(ng["detected_markers"] / ng["total_markers"], 4)
            ng["kpm"] = round(
                (ng["raw_kmer_hits"] / ng["total_markers"]) * (1_000_000.0 / kmers_scanned) * 100.0,
                4,
            )

    # Individual anchor marker breakdown
    anchor_hits: dict[str, dict[str, Any]] = {}
    for m in marker_raw.get("markers", []):
        mid = m["marker_id"]
        hits = int(m["kmer_hits"])
        anchor_hits[mid] = {
            "group": GROUP_DISPLAY.get(m["group"], m["group"]),
            "raw_kmer_hits": hits,
            "raw_read_hits": int(m["read_hits"]),
            "kpm": round(hits * (1_000_000.0 / kmers_scanned), 4),
        }

    hk_hits = expr_summary["housekeeping_total_hits"] if expr_summary else 0
    low_depth = (reads_scanned < min_depth_reads) and (hk_hits < min_hk_hits)

    # Rank tumor groups that have >= 1 detected marker and >= min_marker_hits
    active = [
        (g, ng)
        for g, ng in normalized_groups.items()
        if ng["detected_markers"] >= 1 and ng["raw_kmer_hits"] >= min_marker_hits
    ]
    active.sort(
        key=lambda item: (item[1]["detected_fraction"], item[1]["detected_markers"], item[1]["raw_kmer_hits"]),
        reverse=True,
    )

    if not active:
        predicted = "Unassigned"
        confidence_flag = "insufficient_depth" if low_depth else "low_marker_signal"
    elif len(active) >= 2:
        top_g, top_s = active[0]
        sec_g, sec_s = active[1]
        # Mixed/Contaminated if second group has substantial independent support
        if (
            sec_s["detected_markers"] >= 2
            or (sec_s["detected_fraction"] >= 0.30 and sec_s["raw_kmer_hits"] >= max(4, int(0.15 * top_s["raw_kmer_hits"])))
        ) and (
            top_s["detected_markers"] >= 2
            or top_s["raw_kmer_hits"] >= max(4, min_marker_hits)
        ):
            predicted = "Mixed/Contaminated"
            confidence_flag = "high_confidence_mixed" if not low_depth else "low_depth_mixed"
        else:
            predicted = top_g
            if low_depth and top_s["raw_kmer_hits"] < 5:
                confidence_flag = "insufficient_depth"
            elif top_s["detected_markers"] >= 2 or top_s["raw_kmer_hits"] >= 5:
                confidence_flag = "high_confidence"
            else:
                confidence_flag = "moderate_confidence"
    else:
        top_g, top_s = active[0]
        predicted = top_g
        if low_depth and top_s["raw_kmer_hits"] < 5:
            confidence_flag = "insufficient_depth"
        elif top_s["detected_markers"] >= 2 or top_s["raw_kmer_hits"] >= 5:
            confidence_flag = "high_confidence"
        else:
            confidence_flag = "moderate_confidence"

    return {
        "predicted_group": predicted,
        "confidence_flag": confidence_flag,
        "reads_scanned": reads_scanned,
        "bases_scanned": int(marker_raw.get("bases_scanned", 0)),
        "kmers_scanned": kmers_scanned,
        "tumor_groups": normalized_groups,
        "shared_or_control_markers": shared_markers,
        "markers": anchor_hits,
    }


def render_terminal_summary(report: dict[str, Any]) -> str:
    clf = report["classification"]
    expr = report.get("expression")
    lines = [
        "=" * 72,
        f"mc38-check | Input: {report['input']} | k={report['k']} | Reads: {clf['reads_scanned']:,}",
        f"Predicted Group: {clf['predicted_group']}  [{clf['confidence_flag']}]",
        "-" * 72,
        "Tumor Group Scores:",
        f"  {'Group':8s} {'Detected':10s} {'Fraction':10s} {'KmerHits':10s} {'KPM':10s}",
    ]
    for g in TUMOR_GROUPS_ORDER:
        s = clf["tumor_groups"][g]
        lines.append(
            f"  {g:8s} {s['detected_markers']:2d}/{s['total_markers']:<7d} {s['detected_fraction']:<10.3f} {s['raw_kmer_hits']:<10d} {s['kpm']:<10.2f}"
        )

    lines.append("-" * 72)
    lines.append("Key Anchor Markers (raw hits / KPM):")
    for mid, mdata in clf["markers"].items():
        if mdata["raw_kmer_hits"] > 0 or mid in ("Ptpn11_G503V", "Kras_G13R", "Adpgk_R304M", "Rpl18_Q125R") or "Apc" in mid or "Rpa1" in mid:
            lines.append(
                f"  {mid:24s} [{mdata['group']:8s}] hits={mdata['raw_kmer_hits']:<5d} kpm={mdata['kpm']:.3f}"
            )

    if expr:
        cats = expr["categories"]
        lines.extend(
            [
                "-" * 72,
                f"Unbiased Expression Panel (HK median KPM={expr['housekeeping_median_kpm']:.2f}, HK total hits={expr['housekeeping_total_hits']}):",
                f"  Intestinal Epithelial : mean_kpm={cats['intestinal_epithelial']['mean_kpm']:.2f}, HK_ratio={cats['intestinal_epithelial']['mean_hk_ratio']:.3f} ({cats['intestinal_epithelial']['genes_detected']}/{cats['intestinal_epithelial']['gene_count']} genes)",
                f"  Mesenchymal / Sarcoma : mean_kpm={cats['mesenchymal_sarcoma']['mean_kpm']:.2f}, HK_ratio={cats['mesenchymal_sarcoma']['mean_hk_ratio']:.3f} ({cats['mesenchymal_sarcoma']['genes_detected']}/{cats['mesenchymal_sarcoma']['gene_count']} genes)",
                f"  Housekeeping Controls : mean_kpm={cats['housekeeping']['mean_kpm']:.2f}, HK_ratio={cats['housekeeping']['mean_hk_ratio']:.3f} ({cats['housekeeping']['genes_detected']}/{cats['housekeeping']['gene_count']} genes)",
                f"  Intestinal / Mesenchymal Ratio: {expr['intestinal_to_mesenchymal_ratio']}",
            ]
        )
    lines.append("=" * 72)
    return "\n".join(lines)


def run_check(
    input_target: str,
    markers_tsv: Path | None = None,
    expr_tsv: Path | None = None,
    k: int = 27,
    min_hits: int = 2,
    max_reads: int = 1_000_000,
    min_depth_reads: int = 50_000,
    min_hk_hits: int = 20,
) -> dict[str, Any]:
    if markers_tsv is None:
        markers_tsv = DEFAULT_TUMOR_MARKERS if DEFAULT_TUMOR_MARKERS.exists() else SEED_TUMOR_MARKERS
    if expr_tsv is None and DEFAULT_EXPR_PANEL.exists():
        expr_tsv = DEFAULT_EXPR_PANEL

    if input_target == "-":
        # Buffer bounded stdin once so both marker and expression scorers can inspect it
        with tempfile.NamedTemporaryFile(prefix="mc38_stdin_", suffix=".fastq", delete=False) as tf:
            tmp_path = Path(tf.name)
            reads = 0
            lines_w = 0
            fmt = None
            for raw in sys.stdin.buffer:
                if fmt is None and raw.strip():
                    fmt = ">" if raw.lstrip().startswith(b">") else "@"
                if fmt == "@":
                    if lines_w % 4 == 0 and reads >= max_reads:
                        break
                    tf.write(raw)
                    lines_w += 1
                    if lines_w % 4 == 0:
                        reads += 1
                else:
                    if raw.startswith(b">"):
                        if reads >= max_reads:
                            break
                        reads += 1
                    tf.write(raw)
        try:
            marker_raw = stream_input_to_kmer_index(str(tmp_path), markers_tsv, k, min_hits, max_reads)
            expr_raw = stream_input_to_kmer_index(str(tmp_path), expr_tsv, k, 1, max_reads) if expr_tsv else None
        finally:
            tmp_path.unlink(missing_ok=True)
    else:
        marker_raw = stream_input_to_kmer_index(input_target, markers_tsv, k, min_hits, max_reads)
        expr_raw = stream_input_to_kmer_index(input_target, expr_tsv, k, 1, max_reads) if expr_tsv else None

    expr_summary = compute_expression_summary(expr_raw) if expr_raw else None
    clf = classify_tumor_sample(
        marker_raw,
        expr_summary,
        min_depth_reads=min_depth_reads,
        min_hk_hits=min_hk_hits,
        min_marker_hits=min_hits,
    )
    return {
        "tool": "mc38-check",
        "version": "0.2.0",
        "input": input_target,
        "k": k,
        "max_reads": max_reads,
        "markers_panel": str(markers_tsv),
        "expression_panel": str(expr_tsv) if expr_tsv else None,
        "classification": clf,
        "expression": expr_summary,
    }


def main() -> int:
    parser = argparse.ArgumentParser(
        prog="mc38-check",
        description="Lightweight k-mer classifier & intestinal/mesenchymal expression scorer for MC38 RNA-seq/WES.",
    )
    parser.add_argument("input", help="Local FASTQ/FASTA (.gz supported), '-' for stdin, or SRA/ENA accession (SRR/ERR/DRR)")
    parser.add_argument("--markers", type=Path, default=None, help="Tumor marker TSV (default: data/tumor_markers_27mer.tsv)")
    parser.add_argument("--expr-panel", type=Path, default=None, help="Unbiased expression panel TSV (default: data/expression_panel_kmers.tsv)")
    parser.add_argument("-k", type=int, default=27, help="Canonical k-mer length 25..31 (default: 27)")
    parser.add_argument("--min-hits", type=int, default=2, help="Min k-mer hits to call a marker detected (default: 2)")
    parser.add_argument("--max-reads", type=int, default=1_000_000, help="Max reads to scan/stream (default: 1,000,000)")
    parser.add_argument("--min-depth-reads", type=int, default=50_000, help="Min reads before insufficient_depth flag")
    parser.add_argument("--min-hk-hits", type=int, default=20, help="Min housekeeping k-mer hits before insufficient_depth flag")
    parser.add_argument("--json-out", type=Path, default=None, help="Write structured JSON report to file")
    parser.add_argument("--json", action="store_true", help="Print JSON only to stdout")
    args = parser.parse_args()

    report = run_check(
        args.input,
        markers_tsv=args.markers,
        expr_tsv=args.expr_panel,
        k=args.k,
        min_hits=args.min_hits,
        max_reads=args.max_reads,
        min_depth_reads=args.min_depth_reads,
        min_hk_hits=args.min_hk_hits,
    )

    if args.json_out:
        args.json_out.parent.mkdir(parents=True, exist_ok=True)
        args.json_out.write_text(json.dumps(report, indent=2), encoding="utf-8")

    if args.json:
        print(json.dumps(report, indent=2))
    else:
        print(render_terminal_summary(report))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
