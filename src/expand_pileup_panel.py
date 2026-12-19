#!/usr/bin/env python3
"""Batch-fetch ~100 well-expressed mouse RefSeq mRNAs for high-sensitivity
transcriptome pileup, SNV discovery, and SBS6 spectrum calculation.
"""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import httpx

EUTILS_BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
HEADERS = {"User-Agent": "mc38-check/0.2 (batch-refseq-panel)"}

EXTRA_MOUSE_GENES = [
    # High-expression housekeeping, ribosomal, translation, chaperones (high RNA-seq coverage for spectra!)
    "Eef1a1", "Eef2", "Pabpc1", "Npm1", "Ybx1", "Ncl", "Ptma", "Hsp90ab1", "Hsp90aa1", "Hspa8",
    "Tuba1b", "Tubb5", "Pkm", "Eno1", "Aldoa", "Ldha", "Pgk1", "Ppia", "Fth1", "B2m",
    "Rps3", "Rps6", "Rps8", "Rps14", "Rps18", "Rpl4", "Rpl5", "Rpl10", "Rpl11", "Rpl19",
    "Hnrnpa1", "Hnrnpk", "Hnrnpu", "Srsf1", "Srsf2", "Ubc", "Psma1", "Psmb4", "Canx", "Calr",
    "Gnb2l1", "Rack1", "Tpt1", "Fau", "Rplp0", "Rplp1", "Rps27a", "Cox4i1", "Atp5b", "Slc25a5",
    # Cancer, DNA repair, interferon, MHC, and MC38 mutated genes from Yadav/Schrors/Zhong/#290
    "H2-K1", "H2-D1", "Stat1", "Irf1", "Isg15", "Ifit1", "Ifit3", "Oas1a", "Tap1", "Tap2",
    "Nras", "Hras", "Rb1", "Cdkn2a", "Mdm2", "Nf1", "Pten", "Stk11", "Keap1", "Myc",
    "Msh2", "Msh6", "Pold1", "Pole", "Brca1", "Brca2", "Atm", "Atr", "Arid1a", "Kmt2d",
    "Setd2", "Crebbp", "Ep300", "Jak1", "Jak2", "Fbxw7", "Erbb2", "Egfr", "Met", "Tgfbr2",
    "Med12", "Tmem135", "Aatf", "Cpne1", "Mllt6", "Gtf2i", "Rbm10", "Sf3b1", "U2af1", "Ddx3x",
    # Intestinal vs fibroblast/stromal biology
    "Cdx2", "Sox9", "Klf5", "Lgr5", "Olfm4", "Muc2", "Tff3", "Krt8", "Krt18", "Krt19",
    "Krt20", "Cldn4", "Cldn7", "Tjp1", "Cdh1", "Acta2", "Fap", "Pdgfra", "Pdgfrb", "Sparc",
]


def polite_get(client: httpx.Client, url: str, params: dict[str, object], last_call: list[float]) -> str:
    for attempt in range(4):
        elapsed = time.monotonic() - last_call[0]
        if elapsed < 0.38:
            time.sleep(0.38 - elapsed)
        last_call[0] = time.monotonic()
        resp = client.get(url, params=params, timeout=45.0)
        if resp.status_code in (429, 500, 502, 503, 504):
            time.sleep(1.5 * (2**attempt))
            continue
        resp.raise_for_status()
        return resp.text
    raise RuntimeError(f"Failed GET {url}")


def parse_fasta(text: str) -> list[tuple[str, str]]:
    out: list[tuple[str, str]] = []
    hdr = ""
    seq: list[str] = []
    for line in text.splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if hdr:
                out.append((hdr, "".join(seq).upper()))
            hdr = line[1:]
            seq = []
        else:
            seq.append(line)
    if hdr:
        out.append((hdr, "".join(seq).upper()))
    return out


def main() -> int:
    data_dir = Path(__file__).resolve().parents[1] / "data"
    base_fa = data_dir / "refseq_panel_mrna.fa"
    out_fa = data_dir / "refseq_expanded_mrna.fa"

    existing: dict[str, str] = {}
    for hdr, seq in parse_fasta(base_fa.read_text(encoding="utf-8")):
        gene = hdr.split("|")[0]
        existing[gene] = (hdr, seq)  # type: ignore[assignment]

    to_fetch = [g for g in EXTRA_MOUSE_GENES if g not in existing]
    last_call = [0.0]
    fetched_records: dict[str, tuple[str, str]] = {}

    with httpx.Client(headers=HEADERS, follow_redirects=True) as client:
        # Batch esearch on nuccore in chunks of 18 genes
        all_uids: list[str] = []
        for i in range(0, len(to_fetch), 18):
            chunk = to_fetch[i : i + 18]
            gene_or = " OR ".join(f'"{g}"[Gene Name]' for g in chunk)
            term = (
                f'({gene_or}) AND "Mus musculus"[Organism] '
                f'AND srcdb_refseq[Properties] AND biomol_mrna[Properties]'
            )
            es_txt = polite_get(
                client,
                f"{EUTILS_BASE}/esearch.fcgi",
                {"db": "nuccore", "term": term, "retmax": 250, "retmode": "json"},
                last_call,
            )
            uids = json.loads(es_txt).get("esearchresult", {}).get("idlist", [])
            all_uids.extend(uids)
            print(f"[batch-search] chunk {i//18 + 1}: {len(uids)} NM_ hits", file=sys.stderr)

        # Fetch esummary in chunks of 150 to select 1 canonical NM_ per target gene
        target_lower = {g.lower(): g for g in to_fetch}
        best_acc_for_gene: dict[str, tuple[int, int, str]] = {}
        for i in range(0, len(all_uids), 150):
            chunk = all_uids[i : i + 150]
            sum_txt = polite_get(
                client,
                f"{EUTILS_BASE}/esummary.fcgi",
                {"db": "nuccore", "id": ",".join(chunk), "retmode": "json"},
                last_call,
            )
            res = json.loads(sum_txt).get("result", {})
            for uid in chunk:
                doc = res.get(uid, {})
                acc = doc.get("accessionversion") or doc.get("caption") or ""
                title = doc.get("title") or ""
                slen = int(doc.get("slen") or 0)
                if not acc.startswith("NM_") or slen < 300:
                    continue
                # Extract symbol in parentheses: "Mus musculus ... (Eef1a1), ..."
                matched_sym = None
                if "(" in title and ")" in title:
                    for part in title.split("(")[1:]:
                        cand = part.split(")")[0].strip().lower()
                        if cand in target_lower:
                            matched_sym = target_lower[cand]
                            break
                if matched_sym is None:
                    continue
                is_v1 = 1 if "transcript variant 1" in title.lower() else 0
                score = (is_v1, slen, acc)
                if matched_sym not in best_acc_for_gene or score > best_acc_for_gene[matched_sym]:
                    best_acc_for_gene[matched_sym] = score

        print(f"[resolve] Matched {len(best_acc_for_gene)}/{len(to_fetch)} extra RefSeq mRNAs", file=sys.stderr)

        accs = [v[2] for v in best_acc_for_gene.values()]
        acc_to_gene = {v[2]: g for g, v in best_acc_for_gene.items()}
        for i in range(0, len(accs), 40):
            chunk = accs[i : i + 40]
            fa_txt = polite_get(
                client,
                f"{EUTILS_BASE}/efetch.fcgi",
                {"db": "nuccore", "id": ",".join(chunk), "rettype": "fasta", "retmode": "text"},
                last_call,
            )
            for hdr, seq in parse_fasta(fa_txt):
                acc_tok = hdr.split()[0]
                gene = acc_to_gene.get(acc_tok)
                if gene:
                    fetched_records[gene] = (f"{gene}|{acc_tok}|expanded_panel", seq)

    with out_fa.open("w", encoding="utf-8") as fh:
        for gene, (hdr, seq) in existing.items():
            fh.write(f">{hdr}\n{seq}\n")
        for gene in sorted(fetched_records.keys()):
            hdr, seq = fetched_records[gene]
            fh.write(f">{hdr}\n{seq}\n")

    total = len(existing) + len(fetched_records)
    print(f"[write] {out_fa} ({total} transcripts total)", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
