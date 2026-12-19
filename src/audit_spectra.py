#!/usr/bin/env python3
"""Substitution spectrum, transcriptional strand bias, and germline/somatic sharing audit.

Supports:
1. Pyrimidine-normalized 6-class SBS spectra (C>A, C>G, C>T, T>A, T>C, T>G) from VCF/TSV/MAF.
2. Transcriptional strand bias for bulky-adduct signatures (coding-strand G>T vs C>A).
3. Cosine similarity + multinomial bootstrap 95% confidence intervals.
4. Pairwise germline discordance and somatic marker sharing audits across tumor groups.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import random
import sys
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

SBS6_CLASSES = ("C>A", "C>G", "C>T", "T>A", "T>C", "T>G")

COMPLEMENT = {
    "A": "T",
    "T": "A",
    "C": "G",
    "G": "C",
}


def normalize_sbs6(ref: str, alt: str) -> str | None:
    """Normalize a single-nucleotide substitution to its pyrimidine-context SBS6 class."""
    r = ref.strip().upper()
    a = alt.strip().upper()
    if len(r) != 1 or len(a) != 1 or r == a:
        return None
    if r not in COMPLEMENT or a not in COMPLEMENT:
        return None
    if r in ("C", "T"):
        return f"{r}>{a}"
    return f"{COMPLEMENT[r]}>{COMPLEMENT[a]}"


def compute_sbs6_counts(variants: list[dict[str, str]]) -> dict[str, int]:
    counts = {cls: 0 for cls in SBS6_CLASSES}
    for v in variants:
        cls = normalize_sbs6(v.get("ref", ""), v.get("alt", ""))
        if cls is not None:
            counts[cls] += 1
    return counts


def sbs6_shares(counts: dict[str, int]) -> dict[str, float]:
    total = sum(counts.get(cls, 0) for cls in SBS6_CLASSES)
    if total == 0:
        return {cls: 0.0 for cls in SBS6_CLASSES}
    return {cls: counts.get(cls, 0) / total for cls in SBS6_CLASSES}


def cosine_similarity(vec_a: list[float], vec_b: list[float]) -> float:
    if len(vec_a) != len(vec_b):
        raise ValueError("Vectors must have equal length")
    dot = sum(x * y for x, y in zip(vec_a, vec_b))
    norm_a = math.sqrt(sum(x * x for x in vec_a))
    norm_b = math.sqrt(sum(y * y for y in vec_b))
    if norm_a == 0.0 or norm_b == 0.0:
        return 0.0
    return dot / (norm_a * norm_b)


def wilson_ci(successes: int, total: int, z: float = 1.959963984540054) -> tuple[float, float]:
    """Wilson score 95% confidence interval for a binomial proportion."""
    if total <= 0:
        return (0.0, 0.0)
    p = successes / total
    z2 = z * z
    denom = 1.0 + z2 / total
    center = (p + z2 / (2.0 * total)) / denom
    half = (z * math.sqrt((p * (1.0 - p) + z2 / (4.0 * total)) / total)) / denom
    return (max(0.0, center - half), min(1.0, center + half))


def bootstrap_spectrum_ci(
    counts_a: dict[str, int],
    counts_b: dict[str, int] | None = None,
    n_boot: int = 2000,
    seed: int = 42,
) -> dict[str, Any]:
    """Compute shares with Wilson 95% CIs and optional bootstrap CI for cosine similarity."""
    total_a = sum(counts_a.get(c, 0) for c in SBS6_CLASSES)
    shares_a = sbs6_shares(counts_a)
    ca_ci = wilson_ci(counts_a.get("C>A", 0), total_a)
    ct_ci = wilson_ci(counts_a.get("C>T", 0), total_a)

    result: dict[str, Any] = {
        "total_sbs": total_a,
        "counts": {c: counts_a.get(c, 0) for c in SBS6_CLASSES},
        "shares": {c: round(shares_a[c], 6) for c in SBS6_CLASSES},
        "c_to_a_share_ci95": [round(ca_ci[0], 6), round(ca_ci[1], 6)],
        "c_to_t_share_ci95": [round(ct_ci[0], 6), round(ct_ci[1], 6)],
    }

    if counts_b is not None:
        vec_a = [float(counts_a.get(c, 0)) for c in SBS6_CLASSES]
        vec_b = [float(counts_b.get(c, 0)) for c in SBS6_CLASSES]
        obs_cos = cosine_similarity(vec_a, vec_b)
        total_b = sum(counts_b.get(c, 0) for c in SBS6_CLASSES)

        rng = random.Random(seed)
        probs_a = [counts_a.get(c, 0) / total_a for c in SBS6_CLASSES] if total_a > 0 else [1 / 6] * 6
        probs_b = [counts_b.get(c, 0) / total_b for c in SBS6_CLASSES] if total_b > 0 else [1 / 6] * 6

        cos_samples: list[float] = []
        if total_a > 0 and total_b > 0:
            for _ in range(n_boot):
                draw_a = rng.choices(range(6), weights=probs_a, k=total_a)
                draw_b = rng.choices(range(6), weights=probs_b, k=total_b)
                ca = [0.0] * 6
                cb = [0.0] * 6
                for idx in draw_a:
                    ca[idx] += 1.0
                for idx in draw_b:
                    cb[idx] += 1.0
                cos_samples.append(cosine_similarity(ca, cb))
            cos_samples.sort()
            lo = cos_samples[int(0.025 * n_boot)]
            hi = cos_samples[min(n_boot - 1, int(0.975 * n_boot))]
        else:
            lo, hi = 0.0, 0.0

        result["cosine_similarity"] = round(obs_cos, 6)
        result["cosine_ci95"] = [round(lo, 6), round(hi, 6)]

    return result


def compute_strand_bias(variants: list[dict[str, str]]) -> dict[str, Any]:
    """Count coding-strand G>T vs C>A mutations (expected G>T > C>A for transcribed bulky adducts).

    Expects optional fields:
      - ref, alt
      - tx_strand ('+' or '-')
      - expressed ('1'/'true'/'yes' or '0'/'false'/'no', optional; defaults to 'all')
    """
    buckets: dict[str, dict[str, int]] = defaultdict(lambda: {"coding_G>T": 0, "coding_C>A": 0})
    for v in variants:
        r = v.get("ref", "").strip().upper()
        a = v.get("alt", "").strip().upper()
        strand = v.get("tx_strand", "").strip()
        if strand not in ("+", "-"):
            continue
        # Convert genomic ref>alt to coding-strand base change
        coding_ref = r if strand == "+" else COMPLEMENT.get(r, "")
        coding_alt = a if strand == "+" else COMPLEMENT.get(a, "")
        exp_flag = v.get("expressed", "all").strip().lower()
        bucket = "expressed" if exp_flag in ("1", "true", "yes", "expressed") else (
            "silent" if exp_flag in ("0", "false", "no", "silent") else "all"
        )
        if coding_ref == "G" and coding_alt == "T":
            buckets[bucket]["coding_G>T"] += 1
        elif coding_ref == "C" and coding_alt == "A":
            buckets[bucket]["coding_C>A"] += 1

    summary: dict[str, Any] = {}
    for bucket, counts in buckets.items():
        gt = counts["coding_G>T"]
        ca = counts["coding_C>A"]
        tot = gt + ca
        ratio = (gt / ca) if ca > 0 else (float("inf") if gt > 0 else 0.0)
        gt_ci = wilson_ci(gt, tot)
        summary[bucket] = {
            "coding_G>T": gt,
            "coding_C>A": ca,
            "total_CA_class": tot,
            "G>T_fraction": round(gt / tot, 6) if tot > 0 else 0.0,
            "G>T_fraction_ci95": [round(gt_ci[0], 6), round(gt_ci[1], 6)],
            "G>T_to_C>A_ratio": round(ratio, 4) if math.isfinite(ratio) else "inf",
        }
    return summary


def audit_variant_sharing(
    sample_variants: dict[str, set[str]],
    min_group_fraction: float = 0.5,
    sample_groups: dict[str, str] | None = None,
) -> dict[str, Any]:
    """Audit pairwise sharing and cross-group shared variants (for somatic or germline checks)."""
    samples = sorted(sample_variants.keys())
    pairwise: list[dict[str, Any]] = []
    for i in range(len(samples)):
        for j in range(i + 1, len(samples)):
            sa, sb = samples[i], samples[j]
            va, vb = sample_variants[sa], sample_variants[sb]
            shared = len(va & vb)
            union = len(va | vb)
            diff = union - shared
            pairwise.append(
                {
                    "sample_a": sa,
                    "sample_b": sb,
                    "count_a": len(va),
                    "count_b": len(vb),
                    "shared": shared,
                    "union": union,
                    "discordant": diff,
                    "discordance_rate": round(diff / union, 6) if union > 0 else 0.0,
                    "jaccard": round(shared / union, 6) if union > 0 else 0.0,
                }
            )

    result: dict[str, Any] = {"pairwise": pairwise}

    if sample_groups:
        groups = defaultdict(list)
        for s in samples:
            grp = sample_groups.get(s, "UNASSIGNED")
            groups[grp].append(s)

        all_vars = set().union(*sample_variants.values()) if sample_variants else set()
        cross_group_shared: list[dict[str, Any]] = []
        for var_id in sorted(all_vars):
            present_groups: list[str] = []
            group_fracs: dict[str, float] = {}
            for grp, members in sorted(groups.items()):
                hits = sum(1 for m in members if var_id in sample_variants[m])
                frac = hits / len(members) if members else 0.0
                group_fracs[grp] = round(frac, 4)
                if frac >= min_group_fraction:
                    present_groups.append(grp)
            if len(present_groups) >= 2:
                cross_group_shared.append(
                    {
                        "variant_id": var_id,
                        "groups_meeting_threshold": present_groups,
                        "group_fractions": group_fracs,
                    }
                )
        result["group_counts"] = {g: len(ms) for g, ms in sorted(groups.items())}
        result["cross_group_shared_variants"] = cross_group_shared
        result["cross_group_shared_count"] = len(cross_group_shared)

    return result


def load_variants_tsv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        return [dict(row) for row in reader]


def main() -> int:
    parser = argparse.ArgumentParser(description="Audit SBS6 spectra, strand bias, and variant sharing.")
    sub = parser.add_subparsers(dest="cmd", required=True)

    p_spec = sub.add_parser("spectrum", help="Compute SBS6 spectrum and optional cosine comparison.")
    p_spec.add_argument("--input", type=Path, required=True, help="TSV with columns: ref, alt[, tx_strand, expressed]")
    p_spec.add_argument("--compare", type=Path, default=None, help="Optional second TSV for cosine similarity.")
    p_spec.add_argument("--n-boot", type=int, default=2000)

    p_share = sub.add_parser("sharing", help="Audit pairwise/group variant sharing from TSV.")
    p_share.add_argument("--input", type=Path, required=True, help="TSV with columns: sample_id, group, variant_id")
    p_share.add_argument("--min-group-fraction", type=float, default=0.5)

    args = parser.parse_args()

    if args.cmd == "spectrum":
        vars_a = load_variants_tsv(args.input)
        counts_a = compute_sbs6_counts(vars_a)
        counts_b = compute_sbs6_counts(load_variants_tsv(args.compare)) if args.compare else None
        report = {
            "spectrum": bootstrap_spectrum_ci(counts_a, counts_b, n_boot=args.n_boot),
            "strand_bias": compute_strand_bias(vars_a),
        }
        print(json.dumps(report, indent=2))
        return 0

    if args.cmd == "sharing":
        rows = load_variants_tsv(args.input)
        sample_vars: dict[str, set[str]] = defaultdict(set)
        sample_groups: dict[str, str] = {}
        for r in rows:
            sid = r["sample_id"].strip()
            grp = r.get("group", "UNASSIGNED").strip()
            vid = r["variant_id"].strip()
            sample_vars[sid].add(vid)
            sample_groups[sid] = grp
        report = audit_variant_sharing(
            sample_vars, min_group_fraction=args.min_group_fraction, sample_groups=sample_groups
        )
        print(json.dumps(report, indent=2))
        return 0

    return 1


if __name__ == "__main__":
    raise SystemExit(main())
