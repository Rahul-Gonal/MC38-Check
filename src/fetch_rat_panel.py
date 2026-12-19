#!/usr/bin/env python3
"""Batch-fetch canonical Rattus norvegicus RefSeq mRNAs for CC531 DMH colon control."""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import httpx

EUTILS_BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
HEADERS = {"User-Agent": "mc38-check/0.2 (batch-rat-refseq)"}

RAT_GENES = [
    "Epcam", "Gpa33", "Axin2", "Vil1", "Cdh17", "Lgals4", "Hnf4a",
    "Actb", "Gapdh", "Hprt1", "Rpl13a",
    "Col1a1", "Col1a2", "Vim", "Fn1", "Thy1", "Dcn",
    "Tp53", "Apc", "Kras", "Rpa1", "Ctnnb1", "Braf", "Pik3ca", "Smad4", "Ptpn11",
    "Eef1a1", "Eef2", "Pabpc1", "Npm1", "Ybx1", "Ncl", "Ptma", "Hsp90ab1", "Hsp90aa1", "Hspa8",
    "Tuba1b", "Tubb5", "Pkm", "Eno1", "Aldoa", "Ldha", "Pgk1", "Ppia", "Fth1", "B2m",
    "Rps3", "Rps6", "Rps8", "Rps14", "Rps18", "Rpl4", "Rpl5", "Rpl10", "Rpl11", "Rpl19",
    "Hnrnpa1", "Hnrnpk", "Hnrnpu", "Srsf1", "Srsf2", "Ubc", "Psma1", "Psmb4", "Canx", "Calr",
    "Rack1", "Tpt1", "Fau", "Rplp0", "Rplp1", "Rps27a", "Cox4i1", "Atp5f1b", "Slc25a5",
    "Stat1", "Irf1", "Isg15", "Nras", "Hras", "Rb1", "Cdkn2a", "Mdm2", "Nf1", "Pten",
    "Msh2", "Msh6", "Pold1", "Pole", "Atm", "Arid1a", "Crebbp", "Ep300", "Jak1", "Fbxw7",
    "Cdx2", "Sox9", "Klf5", "Muc2", "Tff3", "Krt8", "Krt18", "Krt19", "Cldn4", "Cdh1",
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
    out_fa = Path(__file__).resolve().parents[1] / "data" / "rat_cc531_refseq_mrna.fa"
    last_call = [0.0]
    target_lower = {g.lower(): g for g in RAT_GENES}
    best_acc_for_gene: dict[str, tuple[int, int, str]] = {}

    with httpx.Client(headers=HEADERS, follow_redirects=True) as client:
        all_uids: list[str] = []
        for i in range(0, len(RAT_GENES), 18):
            chunk = RAT_GENES[i : i + 18]
            gene_or = " OR ".join(f'"{g}"[Gene Name]' for g in chunk)
            term = (
                f'({gene_or}) AND "Rattus norvegicus"[Organism] '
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

        accs = [v[2] for v in best_acc_for_gene.values()]
        acc_to_gene = {v[2]: g for g, v in best_acc_for_gene.items()}
        records: dict[str, tuple[str, str]] = {}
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
                    records[gene] = (f"{gene}|{acc_tok}|rattus_norvegicus", seq)

    with out_fa.open("w", encoding="utf-8") as fh:
        for gene in sorted(records.keys()):
            hdr, seq = records[gene]
            fh.write(f">{hdr}\n{seq}\n")
    print(f"[write] {out_fa} ({len(records)} rat transcripts)", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
