#!/usr/bin/env python3
"""Construct exact codon-verified 27-mer canonical markers from mouse RefSeq CDS."""

from __future__ import annotations

import json
from pathlib import Path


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


def make_snv_27mer(cds: str, codon_1based: int, offset_in_codon: int, expected_wt_base: str, mut_base: str) -> tuple[str, str]:
    pos = (codon_1based - 1) * 3 + offset_in_codon
    wt_b = cds[pos]
    if wt_b != expected_wt_base:
        raise ValueError(f"Expected {expected_wt_base} at CDS pos {pos}, got {wt_b}")
    flank_wt = cds[pos - 13 : pos + 14]
    if len(flank_wt) != 27:
        raise ValueError(f"Flank truncated at pos {pos}")
    flank_mut = flank_wt[:13] + mut_base + flank_wt[14:]
    return flank_wt, flank_mut


def main() -> int:
    data_dir = Path(__file__).resolve().parents[1] / "data"
    cds = read_fa(data_dir / "refseq_panel_cds.fa")

    # Known literature MC38 driver / neoantigen alleles verified against NM_* CDS
    specs = [
        # (marker_id, group, gene, codon_1based, offset_in_codon, wt_base, mut_base, note)
        ("Ptpn11_G503V", "Tumor_A", "Ptpn11", 507, 1, "G", "T", "SHP2 G503V (597aa isoform codon 507, Wang 2021)"),
        ("Adpgk_R304M", "Tumor_A", "Adpgk", 304, 1, "G", "T", "Adpgk R304M neoantigen (Yadav 2014 / Schrörs 2023)"),
        ("Rpl18_Q125R", "Tumor_A", "Rpl18", 125, 1, "A", "G", "Rpl18 Q125R neoantigen (Hos 2019)"),
        ("Dpagt1_V213L", "Tumor_A", "Dpagt1", 213, 0, "G", "T", "Dpagt1 V213L neoantigen (Yadav 2014)"),
        ("Reps1_P45A", "Tumor_A", "Reps1", 45, 0, "C", "G", "Reps1 P45A neoantigen (Yadav 2014)"),
        ("Kras_G13R", "Tumor_C", "Kras", 13, 0, "G", "C", "KRAS G13R driver (Agalioti 2017)"),
    ]

    tsv_path = data_dir / "tumor_markers_seed.tsv"
    meta: list[dict[str, str | int]] = []
    with tsv_path.open("w", encoding="utf-8") as fh:
        fh.write("marker_id\tgroup\tsequence\n")
        for mid, grp, gene, codon, off, wt_b, mut_b, note in specs:
            wt_kmer, mut_kmer = make_snv_27mer(cds[gene], codon, off, wt_b, mut_b)
            fh.write(f"{mid}\t{grp}\t{mut_kmer}\n")
            meta.append(
                {
                    "marker_id": mid,
                    "group": grp,
                    "gene": gene,
                    "cds_codon": codon,
                    "wt_27mer": wt_kmer,
                    "mut_27mer": mut_kmer,
                    "note": note,
                }
            )

    (data_dir / "tumor_markers_seed.json").write_text(json.dumps(meta, indent=2), encoding="utf-8")
    print(f"Wrote {len(meta)} codon-verified 27-mer seed markers -> {tsv_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
