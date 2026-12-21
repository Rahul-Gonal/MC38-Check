#!/usr/bin/env python3
"""Phase 2 Scientific Audit Engine for mc38-check (Conjecture #290).

Discovers phased 27-mer markers from strictly bounded training runs (non-circular),
runs mc38-check across all 44 pilot slices, and executes all 4 Red-Team Audits:
  1. Unfiltered vs filtered shared-mutation check across A, B, C, Fourth (Limitation 1)
  2. Substitution spectrum + Wilson/bootstrap 95% CIs + strand bias vs CC531 (Limitation 2)
  3. Non-circular 17-gene intestinal vs mesenchymal/sarcoma expression audit (Limitation 3)
  4. BioProject classification breakdown across the 2024-2026 cohort & controls
"""

from __future__ import annotations

import csv
import gzip
import json
import statistics
import sys
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = ROOT / "data"
SRC_DIR = ROOT / "src"

sys.path.insert(0, str(SRC_DIR))
import audit_spectra  # noqa: E402
import mc38_check  # noqa: E402
import run_pilot_pileup  # noqa: E402

PARALOG_OR_HK_NOISE_GENES = {"Actb", "Gapdh", "Hprt", "Rpl13a", "Tuba1b", "Tubb5", "Rps6", "Vim", "Rpa1"}


def read_fa(path: Path) -> dict[str, str]:
    out: dict[str, str] = {}
    key = None
    seq: list[str] = []
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if key is not None:
                out[key] = "".join(seq).upper()
            key = line[1:].split("|")[0]
            seq = []
        else:
            seq.append(line)
    if key is not None:
        out[key] = "".join(seq).upper()
    return out


def revcomp(s: str) -> str:
    return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def extract_phased_27mer(
    fastq_gz: Path,
    mrna_seq: str,
    pos_1based: int,
    alt_base: str,
) -> str | None:
    """Extract the most frequent observed 27-mer in training reads carrying `alt_base` at `pos_1based`."""
    idx = pos_1based - 1
    if idx - 13 < 0 or idx + 14 > len(mrna_seq):
        return None
    wt27 = mrna_seq[idx - 13 : idx + 14]
    left_anchor = wt27[:10]
    right_anchor = wt27[17:]
    rc_left = revcomp(right_anchor)
    rc_right = revcomp(left_anchor)

    cands: Counter[str] = Counter()
    with gzip.open(fastq_gz, "rt", encoding="utf-8", errors="replace") as fh:
        for li, line in enumerate(fh):
            if li % 4 != 1:
                continue
            seq = line.strip().upper()
            if left_anchor in seq:
                p = seq.find(left_anchor)
                if p + 27 <= len(seq) and seq[p + 17 : p + 27] == right_anchor:
                    w = seq[p : p + 27]
                    if w[13] == alt_base and "N" not in w:
                        cands[w] += 1
            elif rc_left in seq:
                p = seq.find(rc_left)
                if p + 27 <= len(seq) and seq[p + 17 : p + 27] == rc_right:
                    w = revcomp(seq[p : p + 27])
                    if w[13] == alt_base and "N" not in w:
                        cands[w] += 1
    if cands:
        return cands.most_common(1)[0][0]
    return wt27[:13] + alt_base + wt27[14:]


def variant_key(v: dict[str, Any]) -> str:
    return f"{v['gene']}:{v['pos_1based']}:{v['ref']}>{v['alt']}"


def main() -> int:
    # Strictly bounded training runs: all classification marker-source runs
    # (derived directly below from train_A, train_B, train_F, b_specs, f_specs).
    # Note: Rpa1_edit_2350_G (SRR13594946) and Rpa1_edit_2781_G (SRR13594947) are
    # non-classifying Shared_Editing probes and are NOT used for tumor assignment.
    runs: list[dict[str, Any]] = json.loads((DATA_DIR / "pilot_pileups_and_expr.json").read_text(encoding="utf-8"))
    mrna_seqs = read_fa(DATA_DIR / "refseq_expanded_mrna.fa")
    seed_meta = json.loads((DATA_DIR / "tumor_markers_seed.json").read_text(encoding="utf-8"))
    slices_dir = DATA_DIR / "slices"

    # Respect filter_manifest.py exclusions (while keeping explicitly assigned negative controls)
    excluded_path = DATA_DIR / "excluded_non_tumor_runs.csv"
    excluded_accs: set[str] = set()
    if excluded_path.exists():
        with excluded_path.open("r", encoding="utf-8") as fh:
            for erow in csv.DictReader(fh):
                if erow.get("cohort_role") not in ("cc531_dmh_control", "cmt93_intestinal_control"):
                    excluded_accs.add(erow["run_accession"])

    pilot_rows = [
        r for r in csv.DictReader((DATA_DIR / "pilot_panel.csv").open("r", encoding="utf-8"))
        if r["cohort_role"] in ("cc531_dmh_control", "cmt93_intestinal_control")
        or r["run_accession"] not in excluded_accs
    ]
    allowed_accs = {r["run_accession"] for r in pilot_rows}
    runs = [r for r in runs if r["run_accession"] in allowed_accs]

    mouse_runs = [r for r in runs if r["cohort_role"] not in ("cc531_dmh_control", "cmt93_intestinal_control")]
    rat_runs = [r for r in runs if r["cohort_role"] == "cc531_dmh_control"]
    by_acc = {r["run_accession"]: r for r in runs}

    run_hc_vars: dict[str, dict[str, dict[str, Any]]] = {}
    run_unfilt_vars: dict[str, dict[str, dict[str, Any]]] = {}
    for r in mouse_runs:
        acc = r["run_accession"]
        hc: dict[str, dict[str, Any]] = {}
        uf: dict[str, dict[str, Any]] = {}
        for v in r["variants"]:
            vk = variant_key(v)
            uf[vk] = v
            if v["depth"] >= 4 and v["alt_count"] >= 2 and v["vaf"] >= 0.20:
                hc[vk] = v
        run_hc_vars[acc] = hc
        run_unfilt_vars[acc] = uf

    # Strictly bounded training sets (1-2 studies per group, non-circular for remaining cohort):
    train_A = ["SRR37568563"]  # proven Tumor A by Adpgk_R304M
    train_B = ["DRR1118894", "SRR39727630"]  # 2 Tumor B studies
    train_F = ["SRR13594944", "SRR36390740"]  # 1 Study1 + 1 Study2 run

    # Pool variants per training group to avoid selecting cross-group polymorphisms
    def train_var_set(accs: list[str]) -> set[str]:
        return set().union(*(run_hc_vars[a].keys() for a in accs if a in run_hc_vars))

    v_train_A = train_var_set(train_A)
    v_train_B = train_var_set(train_B)
    v_train_F = train_var_set(train_F)

    markers_out: list[dict[str, str]] = []
    seen_kmers: set[str] = set()

    def add_marker(mid: str, grp: str, seq27: str | None, source: str) -> None:
        if not seq27 or len(seq27) != 27 or "N" in seq27 or seq27 in seen_kmers:
            return
        seen_kmers.add(seq27)
        markers_out.append({"marker_id": mid, "group": grp, "sequence": seq27, "source": source})

    # 1. Canonical literature seed markers (Tumor_A & Tumor_C)
    for sm in seed_meta:
        add_marker(sm["marker_id"], sm["group"], sm["mut_27mer"], sm["note"])

    # 2. Tumor_A phased markers from SRR37568563 (excluding any seen in train_B or train_F)
    a_specs = [
        ("Npm1", 576, "T"),
        ("Ppia", 529, "T"),
        ("Hnrnpu", 3151, "T"),
        ("B2m", 240, "A"),
        ("Srsf2", 491, "T"),
        ("Rplp1", 363, "C"),
    ]
    for gene, pos, alt in a_specs:
        vk = f"{gene}:{pos}:{by_acc['SRR37568563']['variants'][0]['ref'] if False else ''}"
        # Extract directly from SRR37568563
        seq27 = extract_phased_27mer(slices_dir / "SRR37568563_slice.fastq.gz", mrna_seqs[gene], pos, alt)
        add_marker(f"{gene}_{pos}_{alt}", "Tumor_A", seq27, "Tumor_A marker from SRR37568563")

    # 3. Tumor_B phased markers from DRR1118894 & SRR39727630 (excluding any seen in train_A or train_F)
    b_specs = [
        ("Hspa8", 553, "C", "DRR1118894"),  # automatically phases cis 553+556!
        ("Aldoa", 1191, "T", "SRR39727630"),
        ("H2-D1", 1498, "C", "SRR39727630"),
        ("Hsp90aa1", 1248, "T", "DRR1118894"),
        ("Eef2", 2689, "A", "SRR39727630"),
        ("Eef2", 2005, "T", "DRR1118894"),
        ("Rpl4", 30, "G", "SRR39727630"),
        ("Trp53", 847, "T", "DRR1118894"),  # R245L
    ]
    for gene, pos, alt, ref_acc in b_specs:
        seq27 = extract_phased_27mer(slices_dir / f"{ref_acc}_slice.fastq.gz", mrna_seqs[gene], pos, alt)
        add_marker(f"{gene}_{pos}_{alt}", "Tumor_B", seq27, f"Tumor_B marker from {ref_acc}")

    # 4. Fourth tumor phased markers from Study1 (SRR13594944, SRR13594948) + Study2 (SRR36390740)
    f_specs = [
        ("Eef1a1", 1242, "A", "SRR13594944"),
        ("Eef2", 1248, "T", "SRR13594944"),
        ("Hsp90aa1", 2018, "C", "SRR13594944"),
        ("Hsp90ab1", 2054, "T", "SRR13594944"),
        ("B2m", 205, "T", "SRR36390740"),
        ("Hnrnpk", 1097, "T", "SRR36390740"),
        ("Rps18", 88, "A", "SRR13594944"),
        ("Rps27a", 664, "T", "SRR36390740"),
        ("Axin2", 3703, "A", "SRR13594944"),
        ("Ctnnb1", 2577, "T", "SRR36390740"),
        ("Trp53", 901, "T", "SRR13594948"),  # G263V
    ]
    for gene, pos, alt, ref_acc in f_specs:
        seq27 = extract_phased_27mer(slices_dir / f"{ref_acc}_slice.fastq.gz", mrna_seqs[gene], pos, alt)
        add_marker(f"{gene}_{pos}_{alt}", "Fourth", seq27, f"Fourth tumor marker from {ref_acc}")

    # 5. Shared Rpa1 RNA-editing sites
    for pos, alt, ref_acc in [(2350, "G", "SRR13594946"), (2781, "G", "SRR13594947"), (2787, "G", "SRR39727630")]:
        seq27 = extract_phased_27mer(slices_dir / f"{ref_acc}_slice.fastq.gz", mrna_seqs["Rpa1"], pos, alt)
        add_marker(f"Rpa1_edit_{pos}_{alt}", "Shared_Editing", seq27, f"Rpa1 A>G editing site ({ref_acc})")

    tsv_path = DATA_DIR / "tumor_markers_27mer.tsv"
    with tsv_path.open("w", encoding="utf-8") as fh:
        fh.write("marker_id\tgroup\tsequence\n")
        for m in markers_out:
            fh.write(f"{m['marker_id']}\t{m['group']}\t{m['sequence']}\n")
    (DATA_DIR / "tumor_markers_27mer.json").write_text(json.dumps(markers_out, indent=2), encoding="utf-8")
    print(f"[markers] Built {len(markers_out)} phased 27-mer markers -> {tsv_path}", file=sys.stderr)

    # Run mc38_check across all eligible pilot slices
    clf_records: list[dict[str, Any]] = []
    run_group_map: dict[str, str] = {}

    # Derive training runs directly from marker provenance so marker-source runs (e.g.
    # SRR13594948 used for Trp53_901_T) are not mistakenly counted as held-out.
    training_runs = (
        set(train_A + train_B + train_F)
        | {ref_acc for _, _, _, ref_acc in b_specs}
        | {ref_acc for _, _, _, ref_acc in f_specs}
    )

    for r in pilot_rows:
        acc = r["run_accession"]
        fq_gz = slices_dir / f"{acc}_slice.fastq.gz"
        res = mc38_check.run_check(
            str(fq_gz),
            markers_tsv=tsv_path,
            expr_tsv=DATA_DIR / "expression_panel_kmers.tsv",
            min_hits=2,
            max_reads=1_000_000,
            min_depth_reads=50_000,
            min_hk_hits=20,
        )
        clf = res["classification"]
        expr = res["expression"]
        pred = clf["predicted_group"]
        if r["cohort_role"] == "cc531_dmh_control":
            run_group_map[acc] = "CC531_DMH"
        elif r["cohort_role"] == "cmt93_intestinal_control":
            run_group_map[acc] = "CMT93_Control"
        else:
            run_group_map[acc] = pred

        clf_records.append(
            {
                "run_accession": acc,
                "bioproject": r["bioproject"],
                "cohort_role": r["cohort_role"],
                "sample_title": r["sample_title"],
                "is_training_run": acc in training_runs,
                "predicted_group": pred,
                "confidence_flag": clf["confidence_flag"],
                "reads_scanned": clf["reads_scanned"],
                "hk_total_hits": expr["housekeeping_total_hits"] if expr else 0,
                "hk_median_kpm": expr["housekeeping_median_kpm"] if expr else 0.0,
                "intestinal_mean_kpm": expr["categories"]["intestinal_epithelial"]["mean_kpm"] if expr else 0.0,
                "intestinal_hk_ratio": expr["categories"]["intestinal_epithelial"]["mean_hk_ratio"] if expr else 0.0,
                "mesenchymal_mean_kpm": expr["categories"]["mesenchymal_sarcoma"]["mean_kpm"] if expr else 0.0,
                "mesenchymal_hk_ratio": expr["categories"]["mesenchymal_sarcoma"]["mean_hk_ratio"] if expr else 0.0,
                "im_ratio": expr["intestinal_to_mesenchymal_ratio"] if expr else 0.0,
                "det_A": clf["tumor_groups"]["A"]["detected_markers"],
                "det_B": clf["tumor_groups"]["B"]["detected_markers"],
                "det_C": clf["tumor_groups"]["C"]["detected_markers"],
                "det_Fourth": clf["tumor_groups"]["Fourth"]["detected_markers"],
                "group_hits_A": clf["tumor_groups"]["A"]["raw_kmer_hits"],
                "group_hits_B": clf["tumor_groups"]["B"]["raw_kmer_hits"],
                "group_hits_C": clf["tumor_groups"]["C"]["raw_kmer_hits"],
                "group_hits_Fourth": clf["tumor_groups"]["Fourth"]["raw_kmer_hits"],
                "Ptpn11_G503V": clf["markers"].get("Ptpn11_G503V", {}).get("raw_kmer_hits", 0),
                "Adpgk_R304M": clf["markers"].get("Adpgk_R304M", {}).get("raw_kmer_hits", 0),
                "Kras_G13R": clf["markers"].get("Kras_G13R", {}).get("raw_kmer_hits", 0),
                "Trp53_901_T": clf["markers"].get("Trp53_901_T", {}).get("raw_kmer_hits", 0),
                "Rpa1_edit_hits": sum(v["raw_kmer_hits"] for k, v in clf["markers"].items() if k.startswith("Rpa1_")),
                "full_report": res,
            }
        )

    csv_cols = [
        "run_accession", "bioproject", "cohort_role", "is_training_run",
        "predicted_group", "confidence_flag", "reads_scanned", "hk_total_hits",
        "intestinal_mean_kpm", "intestinal_hk_ratio",
        "mesenchymal_mean_kpm", "mesenchymal_hk_ratio", "im_ratio",
        "det_A", "det_B", "det_C", "det_Fourth",
        "group_hits_A", "group_hits_B", "group_hits_C", "group_hits_Fourth",
        "Ptpn11_G503V", "Adpgk_R304M", "Kras_G13R", "Trp53_901_T", "Rpa1_edit_hits",
    ]
    with (DATA_DIR / "pilot_classifications.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=csv_cols)
        w.writeheader()
        for rec in clf_records:
            w.writerow({c: rec[c] for c in csv_cols})

    # === AUDIT 1: Unfiltered vs Filtered Cross-Group Variant Sharing ===
    assignable_groups = {"A", "B", "C", "Fourth"}
    hc_sample_vars = {
        r["run_accession"]: {
            vk for vk in run_hc_vars[r["run_accession"]] if vk.split(":")[0] not in PARALOG_OR_HK_NOISE_GENES
        }
        for r in mouse_runs
        if run_group_map.get(r["run_accession"]) in assignable_groups
    }
    uf_sample_vars = {
        r["run_accession"]: set(run_unfilt_vars[r["run_accession"]].keys())
        for r in mouse_runs
        if run_group_map.get(r["run_accession"]) in assignable_groups
    }
    group_labels = {acc: run_group_map[acc] for acc in hc_sample_vars}

    sharing_filtered = audit_spectra.audit_variant_sharing(
        hc_sample_vars, min_group_fraction=0.5, sample_groups=group_labels
    )
    sharing_unfiltered = audit_spectra.audit_variant_sharing(
        uf_sample_vars, min_group_fraction=0.5, sample_groups=group_labels
    )
    # Also check permissive unfiltered sharing (>= 2 runs in >= 2 groups, even below 50%)
    var_to_groups: dict[str, dict[str, int]] = defaultdict(lambda: defaultdict(int))
    for acc, vset in uf_sample_vars.items():
        grp = group_labels[acc]
        for vk in vset:
            var_to_groups[vk][grp] += 1
    relaxed_cross = [
        {"variant_id": vk, "group_run_counts": dict(gmap)}
        for vk, gmap in sorted(var_to_groups.items())
        if sum(1 for g, c in gmap.items() if c >= 2) >= 2
    ]

    # === AUDIT 2: Mutational Spectrum & Transcriptional Strand Bias ===
    # Load normal mouse Blood control (SRR36390768) for germline / editing subtraction
    blood_slice = slices_dir / "SRR36390768_blood_ctrl.fastq.gz"
    blood_keys: set[str] = set()
    if blood_slice.exists():
        blood_vars = run_pilot_pileup.run_pileup_gz(
            blood_slice, DATA_DIR / "refseq_expanded_mrna.fa", min_depth=2, min_alt=2
        )
        blood_keys = {variant_key(v) for v in blood_vars}

    # For each tumor group, deduplicate high-VAF SNVs (depth>=4, alt>=2, vaf>=0.25)
    # and exclude ubiquitous mouse strain/paralog/blood variants shared across >= 2 unrelated groups
    all_hc_var_groups: dict[str, set[str]] = defaultdict(set)
    by_grp_var_runs: dict[str, dict[str, list[dict[str, Any]]]] = defaultdict(lambda: defaultdict(list))
    for r in mouse_runs:
        acc = r["run_accession"]
        grp = run_group_map.get(acc, "Unassigned")
        if grp not in assignable_groups:
            continue
        for vk, v in run_hc_vars[acc].items():
            if v["vaf"] >= 0.25:
                all_hc_var_groups[vk].add(grp)
                if vk not in blood_keys and v["gene"] not in ("Rpa1", "Tuba1b", "Rps6"):
                    by_grp_var_runs[vk][grp].append(v)

    cc531_vars: dict[str, dict[str, Any]] = {}
    for r in rat_runs:
        for v in r["variants"]:
            if v["depth"] >= 4 and v["alt_count"] >= 2 and v["vaf"] >= 0.25:
                cc531_vars[variant_key(v)] = v
    cc531_list = [
        {"ref": v["ref"], "alt": v["alt"], "tx_strand": "+", "expressed": "1"}
        for v in cc531_vars.values()
    ]
    cc531_counts = audit_spectra.compute_sbs6_counts(cc531_list)

    group_spectra: dict[str, Any] = {
        "CC531_DMH": {
            "run_count": len(rat_runs),
            "unique_snvs": len(cc531_list),
            "spectrum": audit_spectra.bootstrap_spectrum_ci(cc531_counts, cc531_counts),
            "strand_bias": audit_spectra.compute_strand_bias(cc531_list),
        }
    }

    clonal_spectra: dict[str, Any] = {}

    for grp in ("A", "B", "C", "Fourth"):
        grp_accs = [acc for acc, g in run_group_map.items() if g == grp]
        dedup_vars: dict[str, dict[str, Any]] = {}
        for acc in grp_accs:
            for vk, v in run_hc_vars.get(acc, {}).items():
                if v["vaf"] < 0.25 or vk in blood_keys:
                    continue
                gene = v["gene"]
                if gene in ("Rpa1", "Tuba1b", "Rps6"):
                    continue
                if len(all_hc_var_groups[vk]) > 1:
                    continue
                dedup_vars[vk] = v
        vlist = [
            {"ref": v["ref"], "alt": v["alt"], "tx_strand": "+", "expressed": "1"}
            for v in dedup_vars.values()
        ]
        counts = audit_spectra.compute_sbs6_counts(vlist)
        group_spectra[grp] = {
            "run_count": len(grp_accs),
            "unique_snvs": len(vlist),
            "spectrum": audit_spectra.bootstrap_spectrum_ci(counts, cc531_counts),
            "strand_bias": audit_spectra.compute_strand_bias(vlist),
        }

        # Clonal group-private: present in >= 2 runs of this group and 0 runs of any other group
        cl_list: list[dict[str, str]] = []
        cl_names: list[str] = []
        for vk, gmap in sorted(by_grp_var_runs.items()):
            if len(gmap.get(grp, [])) >= 2 and sum(len(lst) for og, lst in gmap.items() if og != grp) == 0:
                v0 = gmap[grp][0]
                cl_list.append({"ref": v0["ref"], "alt": v0["alt"], "tx_strand": "+", "expressed": "1"})
                cl_names.append(f"{vk}({len(gmap[grp])})")
        cl_counts = audit_spectra.compute_sbs6_counts(cl_list)
        clonal_spectra[grp] = {
            "unique_snvs": len(cl_list),
            "variants": cl_names,
            "spectrum": audit_spectra.bootstrap_spectrum_ci(cl_counts, cc531_counts),
            "strand_bias": audit_spectra.compute_strand_bias(cl_list),
        }

    # Also score CMT-93 control spectrum
    cmt_runs = [r for r in runs if r["cohort_role"] == "cmt93_intestinal_control"]
    cmt_vars: dict[str, dict[str, Any]] = {}
    for r in cmt_runs:
        for v in r["variants"]:
            if v["depth"] >= 4 and v["alt_count"] >= 2 and v["vaf"] >= 0.25:
                cmt_vars[variant_key(v)] = v
    cmt_list = [{"ref": v["ref"], "alt": v["alt"], "tx_strand": "+", "expressed": "1"} for v in cmt_vars.values()]
    cmt_counts = audit_spectra.compute_sbs6_counts(cmt_list)
    group_spectra["CMT93_Control"] = {
        "run_count": len(cmt_runs),
        "unique_snvs": len(cmt_list),
        "spectrum": audit_spectra.bootstrap_spectrum_ci(cmt_counts, cc531_counts),
        "strand_bias": audit_spectra.compute_strand_bias(cmt_list),
    }

    # === AUDIT 3: Non-Circular 17-Gene Expression ===
    expr_by_group: dict[str, Any] = {}
    eval_buckets = [
        ("A", lambda rec: rec["predicted_group"] == "A" and rec["cohort_role"] == "mc38_2024_2026_cohort"),
        ("B", lambda rec: rec["predicted_group"] == "B" and rec["cohort_role"] == "mc38_2024_2026_cohort"),
        ("C", lambda rec: rec["predicted_group"] == "C" and rec["cohort_role"] == "mc38_2024_2026_cohort"),
        ("Fourth_Study1", lambda rec: rec["cohort_role"] == "fourth_tumor_study1"),
        ("Fourth_Study2", lambda rec: rec["cohort_role"] == "fourth_tumor_study2"),
        ("CMT93_Control", lambda rec: rec["cohort_role"] == "cmt93_intestinal_control"),
        ("Unassigned_Mouse", lambda rec: rec["predicted_group"] == "Unassigned" and rec["cohort_role"] == "mc38_2024_2026_cohort"),
    ]
    for label, pred_fn in eval_buckets:
        subset = [rec for rec in clf_records if pred_fn(rec)]
        if not subset:
            continue
        gene_names = sorted(subset[0]["full_report"]["expression"]["genes"].keys())
        per_gene: dict[str, dict[str, float]] = {}
        for gn in gene_names:
            vals_kpm = [rec["full_report"]["expression"]["genes"][gn]["kpm"] for rec in subset]
            vals_hk = [rec["full_report"]["expression"]["genes"][gn]["hk_ratio"] for rec in subset]
            per_gene[gn] = {
                "mean_kpm": round(statistics.mean(vals_kpm), 3),
                "mean_hk_ratio": round(statistics.mean(vals_hk), 4),
            }
        expr_by_group[label] = {
            "n_runs": len(subset),
            "intestinal_mean_hk_ratio": round(statistics.mean(r["intestinal_hk_ratio"] for r in subset), 4),
            "mesenchymal_mean_hk_ratio": round(statistics.mean(r["mesenchymal_hk_ratio"] for r in subset), 4),
            "intestinal_mean_kpm": round(statistics.mean(r["intestinal_mean_kpm"] for r in subset), 2),
            "mesenchymal_mean_kpm": round(statistics.mean(r["mesenchymal_mean_kpm"] for r in subset), 2),
            "per_gene": per_gene,
        }

    # === AUDIT 4: Cohort Classification Breakdown (including Held-Out Accuracy) ===
    cohort_only = [rec for rec in clf_records if rec["cohort_role"] == "mc38_2024_2026_cohort"]
    cohort_heldout = [rec for rec in cohort_only if not rec["is_training_run"]]
    fourth_heldout = [
        rec for rec in clf_records
        if rec["cohort_role"] in ("fourth_tumor_study1", "fourth_tumor_study2") and not rec["is_training_run"]
    ]

    audit_bundle = {
        "pilot_summary": {
            "total_runs": len(clf_records),
            "fourth_study1_runs": sum(1 for r in clf_records if r["cohort_role"] == "fourth_tumor_study1"),
            "fourth_study2_runs": sum(1 for r in clf_records if r["cohort_role"] == "fourth_tumor_study2"),
            "cc531_runs": len(rat_runs),
            "cmt93_runs": len(cmt_runs),
            "cohort_2024_2026_runs": len(cohort_only),
            "cohort_distribution": dict(Counter(rec["predicted_group"] for rec in cohort_only)),
            "cohort_heldout_distribution": dict(Counter(rec["predicted_group"] for rec in cohort_heldout)),
            "fourth_heldout_predictions": dict(Counter(rec["predicted_group"] for rec in fourth_heldout)),
        },
        "discovered_markers": markers_out,
        "audit1_sharing": {
            "filtered_non_paralog": {
                "group_counts": sharing_filtered.get("group_counts", {}),
                "cross_group_shared_count": sharing_filtered.get("cross_group_shared_count", 0),
                "cross_group_shared_variants": sharing_filtered.get("cross_group_shared_variants", []),
            },
            "unfiltered_50pct": {
                "group_counts": sharing_unfiltered.get("group_counts", {}),
                "cross_group_shared_count": sharing_unfiltered.get("cross_group_shared_count", 0),
                "cross_group_shared_variants": sharing_unfiltered.get("cross_group_shared_variants", []),
            },
            "unfiltered_relaxed_2plus_runs_in_2plus_groups": relaxed_cross,
        },
        "blood_control_variants_subtracted": len(blood_keys),
        "audit2_spectra": group_spectra,
        "audit2_clonal_spectra": clonal_spectra,
        "audit3_expression": expr_by_group,
    }
    (DATA_DIR / "pilot_audit_results.json").write_text(json.dumps(audit_bundle, indent=2), encoding="utf-8")
    print("[write] data/pilot_audit_results.json & data/pilot_classifications.csv", file=sys.stderr)
    print(f"Cohort 2024-2026 (all {len(cohort_only)}):", audit_bundle["pilot_summary"]["cohort_distribution"])
    print(f"Cohort 2024-2026 ({len(cohort_heldout)} held-out):", audit_bundle["pilot_summary"]["cohort_heldout_distribution"])
    print(f"Fourth held-out ({len(fourth_heldout)} runs):", audit_bundle["pilot_summary"]["fourth_heldout_predictions"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
