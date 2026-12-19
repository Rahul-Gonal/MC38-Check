#!/usr/bin/env python3
"""Fetch canonical Mus musculus RefSeq mRNA & CDS sequences via NCBI E-utilities
and construct non-circular 27-mer panels for:
1. Colonic epithelial markers: Epcam, Gpa33, Axin2, Vil1, Cdh17, Lgals4, Hnf4a
2. Housekeeping controls: Actb, Gapdh, Hprt, Rpl13a
3. Mesenchymal / sarcoma controls: Col1a1, Col1a2, Vim, Fn1, Thy1, Dcn
4. Driver / neoantigen / editing reference transcripts:
   Ptpn11, Kras, Trp53, Apc, Rpa1, Adpgk, Rpl18, Dpagt1, Reps1, Irgq, Smad4, Ctnnb1, Braf, Pik3ca
"""

from __future__ import annotations

import json
import sys
import time
from collections import defaultdict
from pathlib import Path
from typing import Any

import httpx

EUTILS_BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
HEADERS = {"User-Agent": "mc38-check/0.2 (non-circular-panel-builder)"}

PANEL_GENES: dict[str, list[str]] = {
    "intestinal_epithelial": ["Epcam", "Gpa33", "Axin2", "Vil1", "Cdh17", "Lgals4", "Hnf4a"],
    "housekeeping": ["Actb", "Gapdh", "Hprt", "Rpl13a"],
    "mesenchymal_sarcoma": ["Col1a1", "Col1a2", "Vim", "Fn1", "Thy1", "Dcn"],
}

DRIVER_GENES: list[str] = [
    "Ptpn11",
    "Kras",
    "Trp53",
    "Apc",
    "Rpa1",
    "Adpgk",
    "Rpl18",
    "Dpagt1",
    "Reps1",
    "Irgq",
    "Smad4",
    "Ctnnb1",
    "Braf",
    "Pik3ca",
]


def polite_get(client: httpx.Client, url: str, params: dict[str, Any], last_call: list[float]) -> str:
    for attempt in range(4):
        elapsed = time.monotonic() - last_call[0]
        if elapsed < 0.38:
            time.sleep(0.38 - elapsed)
        last_call[0] = time.monotonic()
        resp = client.get(url, params=params, timeout=30.0)
        if resp.status_code in (429, 500, 502, 503, 504):
            time.sleep(1.5 * (2**attempt))
            continue
        resp.raise_for_status()
        return resp.text
    raise RuntimeError(f"Failed GET {url}")


def parse_fasta(text: str) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    hdr = ""
    seq_parts: list[str] = []
    for line in text.splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if hdr:
                records.append((hdr, "".join(seq_parts).upper()))
            hdr = line[1:]
            seq_parts = []
        else:
            seq_parts.append(line)
    if hdr:
        records.append((hdr, "".join(seq_parts).upper()))
    return records


def revcomp(seq: str) -> str:
    return seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def canonical_kmer(kmer: str) -> str:
    rc = revcomp(kmer)
    return kmer if kmer <= rc else rc


def is_clean_kmer(kmer: str) -> bool:
    if len(kmer) < 25 or any(b not in "ACGT" for b in kmer):
        return False
    counts = [kmer.count(b) for b in "ACGT"]
    if min(counts) == 0:
        return False
    if max(counts) > int(0.6 * len(kmer)):
        return False
    # Reject simple homopolymer runs >= 6
    for b in "ACGT":
        if b * 6 in kmer:
            return False
    return True


def resolve_canonical_nm(
    client: httpx.Client,
    gene_symbol: str,
    last_call: list[float],
) -> dict[str, Any]:
    # 1. Search Gene DB
    es_txt = polite_get(
        client,
        f"{EUTILS_BASE}/esearch.fcgi",
        {
            "db": "gene",
            "term": f'"{gene_symbol}"[Gene Name] AND "Mus musculus"[Organism] AND alive[prop]',
            "retmax": 5,
            "retmode": "json",
        },
        last_call,
    )
    gene_ids = json.loads(es_txt).get("esearchresult", {}).get("idlist", [])
    if not gene_ids:
        raise RuntimeError(f"No NCBI Gene hit for {gene_symbol}")

    # Verify exact symbol via esummary
    sum_txt = polite_get(
        client,
        f"{EUTILS_BASE}/esummary.fcgi",
        {"db": "gene", "id": ",".join(gene_ids), "retmode": "json"},
        last_call,
    )
    sum_res = json.loads(sum_txt).get("result", {})
    chosen_gid = gene_ids[0]
    for gid in gene_ids:
        doc = sum_res.get(gid, {})
        if (doc.get("name") or "").lower() == gene_symbol.lower():
            chosen_gid = gid
            break

    # 2. Link Gene -> RefSeq RNA in nuccore
    lnk_txt = polite_get(
        client,
        f"{EUTILS_BASE}/elink.fcgi",
        {
            "dbfrom": "gene",
            "db": "nuccore",
            "id": chosen_gid,
            "linkname": "gene_nuccore_refseqrna",
            "retmode": "json",
        },
        last_call,
    )
    linksets = json.loads(lnk_txt).get("linksets", [])
    nuc_ids: list[str] = []
    if linksets:
        for lsdb in linksets[0].get("linksetdbs", []):
            nuc_ids.extend(str(x) for x in lsdb.get("links", []))

    if not nuc_ids:
        raise RuntimeError(f"No RefSeq RNA links for {gene_symbol} (GeneID {chosen_gid})")

    # 3. Get summaries for linked nuccore IDs, filter to NM_ (curated mRNA)
    nuc_sum_txt = polite_get(
        client,
        f"{EUTILS_BASE}/esummary.fcgi",
        {"db": "nuccore", "id": ",".join(nuc_ids[:30]), "retmode": "json"},
        last_call,
    )
    nuc_res = json.loads(nuc_sum_txt).get("result", {})
    candidates: list[dict[str, Any]] = []
    for nid in nuc_ids[:30]:
        doc = nuc_res.get(nid, {})
        acc = doc.get("accessionversion") or doc.get("caption") or ""
        if acc.startswith("NM_"):
            title = doc.get("title") or ""
            slen = int(doc.get("slen") or 0)
            is_select = ("MANE" in title) or ("transcript variant 1" in title.lower())
            candidates.append(
                {
                    "uid": nid,
                    "accession": acc,
                    "title": title,
                    "slen": slen,
                    "priority": (1 if is_select else 0, -slen),
                }
            )
    if not candidates:
        raise RuntimeError(f"No curated NM_ RefSeq found for {gene_symbol} among {nuc_ids}")

    # Prefer transcript variant 1 / longest curated NM_
    candidates.sort(key=lambda c: (1 if "transcript variant 1" in c["title"].lower() else 0, c["slen"]), reverse=True)
    chosen = candidates[0]

    mrna_fa = polite_get(
        client,
        f"{EUTILS_BASE}/efetch.fcgi",
        {"db": "nuccore", "id": chosen["accession"], "rettype": "fasta", "retmode": "text"},
        last_call,
    )
    cds_fa = polite_get(
        client,
        f"{EUTILS_BASE}/efetch.fcgi",
        {"db": "nuccore", "id": chosen["accession"], "rettype": "fasta_cds_na", "retmode": "text"},
        last_call,
    )
    mrna_recs = parse_fasta(mrna_fa)
    cds_recs = parse_fasta(cds_fa)
    mrna_seq = mrna_recs[0][1] if mrna_recs else ""
    cds_seq = cds_recs[0][1] if cds_recs else ""

    return {
        "gene": gene_symbol,
        "gene_id": chosen_gid,
        "accession": chosen["accession"],
        "title": chosen["title"],
        "mrna_len": len(mrna_seq),
        "cds_len": len(cds_seq),
        "mrna_seq": mrna_seq,
        "cds_seq": cds_seq,
    }


def main() -> int:
    data_dir = Path(__file__).resolve().parents[1] / "data"
    data_dir.mkdir(parents=True, exist_ok=True)
    last_call = [0.0]

    all_genes: list[tuple[str, str]] = []
    for grp, glist in PANEL_GENES.items():
        for g in glist:
            all_genes.append((grp, g))
    for g in DRIVER_GENES:
        all_genes.append(("driver_reference", g))

    gene_records: dict[str, dict[str, Any]] = {}
    with httpx.Client(headers=HEADERS, follow_redirects=True) as client:
        for grp, sym in all_genes:
            if sym in gene_records:
                continue
            rec = resolve_canonical_nm(client, sym, last_call)
            rec["panel_group"] = grp
            gene_records[sym] = rec
            print(
                f"[refseq] {sym:8s} ({grp:21s}) -> {rec['accession']} (mRNA={rec['mrna_len']} bp, CDS={rec['cds_len']} bp)",
                file=sys.stderr,
            )

    # Save full reference FASTA (mRNA + CDS) for local read pileups & marker design
    mrna_fa_path = data_dir / "refseq_panel_mrna.fa"
    cds_fa_path = data_dir / "refseq_panel_cds.fa"
    with mrna_fa_path.open("w", encoding="utf-8") as fm, cds_fa_path.open("w", encoding="utf-8") as fc:
        for sym, rec in gene_records.items():
            fm.write(f">{sym}|{rec['accession']}|{rec['panel_group']}\n{rec['mrna_seq']}\n")
            if rec["cds_seq"]:
                fc.write(f">{sym}|{rec['accession']}|{rec['panel_group']}\n{rec['cds_seq']}\n")

    # Build non-circular 27-mer expression panel ONLY from PANEL_GENES
    k = 27
    kmer_to_genes: dict[str, set[str]] = defaultdict(set)
    gene_candidate_kmers: dict[str, list[str]] = {}

    # Check uniqueness across all 31 fetched transcripts (panel + drivers) to avoid cross-gene collisions
    for sym, rec in gene_records.items():
        seq = rec["cds_seq"] if len(rec["cds_seq"]) >= 300 else rec["mrna_seq"][:-60]
        seen_local: set[str] = set()
        ordered: list[str] = []
        for i in range(0, max(0, len(seq) - k + 1)):
            km = seq[i : i + k]
            if not is_clean_kmer(km):
                continue
            ck = canonical_kmer(km)
            kmer_to_genes[ck].add(sym)
            if ck not in seen_local:
                seen_local.add(ck)
                ordered.append(km)
        gene_candidate_kmers[sym] = ordered

    panel_tsv = data_dir / "expression_panel_kmers.tsv"
    meta_out: dict[str, Any] = {"k": k, "selection_rule": "non_circular_cds_unique_27mers_max_200_per_gene", "genes": {}}
    total_probes = 0

    with panel_tsv.open("w", encoding="utf-8") as out_fh:
        out_fh.write("marker_id\tgroup\tsequence\n")
        for grp, glist in PANEL_GENES.items():
            for sym in glist:
                uniq_kmers = [km for km in gene_candidate_kmers[sym] if len(kmer_to_genes[canonical_kmer(km)]) == 1]
                # Evenly sample up to 200 probes across CDS
                max_probes = 200
                if len(uniq_kmers) > max_probes:
                    step = len(uniq_kmers) / max_probes
                    sampled = [uniq_kmers[int(i * step)] for i in range(max_probes)]
                else:
                    sampled = uniq_kmers
                for idx, km in enumerate(sampled):
                    out_fh.write(f"{sym}_p{idx:03d}\t{grp}:{sym}\t{km}\n")
                total_probes += len(sampled)
                meta_out["genes"][sym] = {
                    "group": grp,
                    "accession": gene_records[sym]["accession"],
                    "gene_id": gene_records[sym]["gene_id"],
                    "mrna_len": gene_records[sym]["mrna_len"],
                    "cds_len": gene_records[sym]["cds_len"],
                    "unique_candidate_kmers": len(uniq_kmers),
                    "panel_probes": len(sampled),
                }

    # Add driver accession summary too
    meta_out["driver_references"] = {
        sym: {
            "accession": rec["accession"],
            "gene_id": rec["gene_id"],
            "mrna_len": rec["mrna_len"],
            "cds_len": rec["cds_len"],
        }
        for sym, rec in gene_records.items()
        if rec["panel_group"] == "driver_reference"
    }
    meta_out["total_expression_probes"] = total_probes

    (data_dir / "panel_metadata.json").write_text(json.dumps(meta_out, indent=2), encoding="utf-8")
    print(f"[write] {panel_tsv} ({total_probes} probes across {sum(len(v) for v in PANEL_GENES.values())} genes)", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
