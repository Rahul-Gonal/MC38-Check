#!/usr/bin/env python3
"""Lightweight NCBI E-utilities, SRA RunInfo, GEO, and Cellosaurus metadata fetcher.

Designed for laptop-scale metadata reconnaissance for Claude Conjectures #290:
- Fetches SRA RunInfo + sample attributes without downloading BAMs/FASTQs.
- Fetches GEO series/sample metadata for expression array comparators.
- Fetches reference metadata for GRCm39 (GCF_000001635.27) and Cellosaurus MC-38 (CVCL_B288).
"""

from __future__ import annotations

import argparse
import csv
import io
import json
import os
import sys
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Any

import httpx

EUTILS_BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
GEO_ACC_URL = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi"
CELLOSAURUS_API = "https://api.cellosaurus.org/cell-line"

DEFAULT_HEADERS = {
    "User-Agent": "mc38-check/0.1 (independent-audit-conjecture-290)"
}


def _polite_sleep(last_call: list[float], min_interval: float = 0.38) -> None:
    now = time.monotonic()
    elapsed = now - last_call[0]
    if elapsed < min_interval:
        time.sleep(min_interval - elapsed)
    last_call[0] = time.monotonic()


def http_get_text(
    client: httpx.Client,
    url: str,
    params: dict[str, Any] | None = None,
    last_call: list[float] | None = None,
    retries: int = 4,
) -> str:
    if last_call is None:
        last_call = [0.0]
    for attempt in range(retries):
        _polite_sleep(last_call)
        try:
            resp = client.get(url, params=params, timeout=30.0)
            if resp.status_code in (429, 500, 502, 503, 504):
                time.sleep(1.5 * (2**attempt))
                continue
            resp.raise_for_status()
            return resp.text
        except httpx.HTTPError:
            if attempt == retries - 1:
                raise
            time.sleep(1.5 * (2**attempt))
    raise RuntimeError(f"Failed GET {url}")


def esearch_uids(
    client: httpx.Client,
    db: str,
    term: str,
    retmax: int = 1000,
    last_call: list[float] | None = None,
) -> tuple[int, list[str]]:
    text = http_get_text(
        client,
        f"{EUTILS_BASE}/esearch.fcgi",
        params={"db": db, "term": term, "retmax": retmax, "retmode": "json"},
        last_call=last_call,
    )
    data = json.loads(text)
    res = data.get("esearchresult", {})
    count = int(res.get("count", 0))
    uids = [str(u) for u in res.get("idlist", [])]
    return count, uids


def fetch_sra_runinfo(
    client: httpx.Client,
    uids: list[str],
    batch_size: int = 150,
    last_call: list[float] | None = None,
) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    for i in range(0, len(uids), batch_size):
        chunk = uids[i : i + batch_size]
        text = http_get_text(
            client,
            f"{EUTILS_BASE}/efetch.fcgi",
            params={"db": "sra", "id": ",".join(chunk), "rettype": "runinfo", "retmode": "text"},
            last_call=last_call,
        )
        reader = csv.DictReader(io.StringIO(text.strip()))
        for row in reader:
            run_acc = (row.get("Run") or "").strip()
            if run_acc and run_acc != "Run":
                rows.append(row)
    return rows


def parse_sra_xml_attributes(xml_text: str) -> dict[str, dict[str, str]]:
    """Extract per-Run sample title, tissue, cell line, and study title from SRA XML."""
    out: dict[str, dict[str, str]] = {}
    if not xml_text.strip():
        return out
    try:
        root = ET.fromstring(xml_text)
    except ET.ParseError:
        return out

    for pkg in root.findall(".//EXPERIMENT_PACKAGE"):
        study_title = (pkg.findtext("./STUDY/DESCRIPTOR/STUDY_TITLE") or "").strip()
        exp_title = (pkg.findtext("./EXPERIMENT/TITLE") or "").strip()
        sample_el = pkg.find("./SAMPLE")
        sample_title = ""
        attrs: dict[str, str] = {}
        if sample_el is not None:
            sample_title = (sample_el.findtext("./TITLE") or "").strip()
            for attr in sample_el.findall("./SAMPLE_ATTRIBUTES/SAMPLE_ATTRIBUTE"):
                tag = (attr.findtext("TAG") or "").strip().lower()
                val = (attr.findtext("VALUE") or "").strip()
                if tag and val:
                    attrs[tag] = val

        tissue = (
            attrs.get("tissue")
            or attrs.get("tissue type")
            or attrs.get("source_name")
            or attrs.get("body_site")
            or ""
        )
        cell_line = (
            attrs.get("cell line")
            or attrs.get("cell_line")
            or attrs.get("cell type")
            or ""
        )
        treatment = attrs.get("treatment") or attrs.get("agent") or ""

        for run_el in pkg.findall("./RUN_SET/RUN"):
            acc = (run_el.attrib.get("accession") or "").strip()
            if not acc:
                continue
            out[acc] = {
                "study_title": study_title,
                "experiment_title": exp_title,
                "sample_title": sample_title,
                "tissue": tissue,
                "cell_line": cell_line,
                "treatment": treatment,
                "sample_attributes_json": json.dumps(attrs, sort_keys=True),
            }
    return out


def fetch_sra_xml_metadata(
    client: httpx.Client,
    uids: list[str],
    batch_size: int = 80,
    last_call: list[float] | None = None,
) -> dict[str, dict[str, str]]:
    merged: dict[str, dict[str, str]] = {}
    for i in range(0, len(uids), batch_size):
        chunk = uids[i : i + batch_size]
        xml_text = http_get_text(
            client,
            f"{EUTILS_BASE}/efetch.fcgi",
            params={"db": "sra", "id": ",".join(chunk), "retmode": "xml"},
            last_call=last_call,
        )
        merged.update(parse_sra_xml_attributes(xml_text))
    return merged


def parse_geo_soft_text(soft_text: str) -> dict[str, Any]:
    """Parse GEO SOFT quick text format into series and sample metadata."""
    series: dict[str, Any] = {"samples": []}
    current_sample: dict[str, Any] | None = None
    target: dict[str, Any] = series

    for raw_line in soft_text.splitlines():
        line = raw_line.strip()
        if not line:
            continue
        if line.startswith("^SERIES"):
            target = series
            series["accession"] = line.split("=", 1)[1].strip()
        elif line.startswith("^SAMPLE"):
            current_sample = {"accession": line.split("=", 1)[1].strip(), "characteristics": []}
            series["samples"].append(current_sample)
            target = current_sample
        elif line.startswith("!Series_") or line.startswith("!Sample_"):
            if "=" not in line:
                continue
            key, val = line.split("=", 1)
            key = key.lstrip("!").strip()
            val = val.strip()
            if key in ("Series_sample_id", "Series_pubmed_id", "Series_relation", "Sample_characteristics_ch1"):
                list_key = "characteristics" if key == "Sample_characteristics_ch1" else key
                target.setdefault(list_key, []).append(val)
            else:
                if key in target:
                    if isinstance(target[key], list):
                        target[key].append(val)
                    else:
                        target[key] = [target[key], val]
                else:
                    target[key] = val
    return series


def fetch_geo_series(
    client: httpx.Client,
    gse_acc: str,
    last_call: list[float] | None = None,
) -> dict[str, Any]:
    soft_text = http_get_text(
        client,
        GEO_ACC_URL,
        params={"acc": gse_acc, "targ": "gsm", "form": "text", "view": "brief"},
        last_call=last_call,
    )
    parsed = parse_geo_soft_text(soft_text)
    series_soft = http_get_text(
        client,
        GEO_ACC_URL,
        params={"acc": gse_acc, "targ": "self", "form": "text", "view": "quick"},
        last_call=last_call,
    )
    series_info = parse_geo_soft_text(series_soft)
    series_info["samples"] = parsed.get("samples", [])
    series_info["sample_count"] = len(series_info["samples"])
    return series_info


def fetch_reference_records(
    client: httpx.Client,
    last_call: list[float] | None = None,
) -> dict[str, Any]:
    records: dict[str, Any] = {}

    # 1. GRCm39 assembly (GCF_000001635.27) via E-utilities assembly db
    _, asm_uids = esearch_uids(client, "assembly", "GCF_000001635.27[Assembly Accession]", retmax=5, last_call=last_call)
    asm_summary: dict[str, Any] = {"accession": "GCF_000001635.27"}
    if asm_uids:
        txt = http_get_text(
            client,
            f"{EUTILS_BASE}/esummary.fcgi",
            params={"db": "assembly", "id": asm_uids[0], "retmode": "json"},
            last_call=last_call,
        )
        data = json.loads(txt)
        doc = data.get("result", {}).get(asm_uids[0], {})
        asm_summary.update(
            {
                "uid": asm_uids[0],
                "assembly_name": doc.get("assemblyname"),
                "organism": doc.get("organism"),
                "taxid": doc.get("taxid"),
                "assembly_status": doc.get("assemblystatus"),
                "release_date": doc.get("asmreleasedate_refseq"),
                "genbank_accession": doc.get("synonym", {}).get("genbank"),
                "refseq_accession": doc.get("synonym", {}).get("refseq"),
                "ftp_path_refseq": doc.get("ftppath_refseq"),
            }
        )
    records["grcm39"] = asm_summary

    # 2. Cellosaurus MC-38 (CVCL_B288)
    cello_txt = http_get_text(
        client,
        f"{CELLOSAURUS_API}/CVCL_B288",
        params={"format": "json"},
        last_call=last_call,
    )
    cello_json = json.loads(cello_txt)
    cell_lines = cello_json.get("Cellosaurus", {}).get("cell-line-list", [])
    if cell_lines:
        cl = cell_lines[0]
        names = [n.get("value") for n in cl.get("name-list", [])]
        diseases = [d.get("value") for d in cl.get("disease-list", [])]
        comments = [
            {"category": c.get("category"), "value": c.get("value")}
            for c in cl.get("comment-list", [])
        ]
        str_list = cl.get("str-list", [])
        records["cellosaurus_mc38"] = {
            "accession": "CVCL_B288",
            "names": names,
            "category": cl.get("category"),
            "sex": cl.get("sex"),
            "species": [s.get("value") for s in cl.get("species-list", [])],
            "diseases": diseases,
            "comments": comments,
            "str_marker_count": len(str_list),
            "str_markers": str_list,
        }
    else:
        records["cellosaurus_mc38"] = {"accession": "CVCL_B288", "raw": cello_json}

    return records


MANIFEST_COLUMNS = [
    "cohort_role",
    "run_accession",
    "bioproject",
    "sra_study",
    "gse_accession",
    "experiment_accession",
    "sample_accession",
    "biosample",
    "library_strategy",
    "library_source",
    "library_selection",
    "library_layout",
    "platform",
    "model",
    "spots",
    "bases",
    "avg_length",
    "size_mb",
    "release_date",
    "load_date",
    "scientific_name",
    "tax_id",
    "tissue",
    "cell_line",
    "treatment",
    "sample_title",
    "sample_name",
    "study_title",
    "reference_genome",
    "cellosaurus_id",
]


def build_manifest_rows(
    cohort_role: str,
    runinfo_rows: list[dict[str, str]],
    xml_attrs: dict[str, dict[str, str]],
    gse_map: dict[str, str] | None = None,
    ref_genome: str = "GCF_000001635.27",
    cellosaurus_id: str = "CVCL_B288",
) -> list[dict[str, str]]:
    gse_map = gse_map or {}
    out: list[dict[str, str]] = []
    for r in runinfo_rows:
        run_acc = r.get("Run", "").strip()
        bp = r.get("BioProject", "").strip()
        srp = r.get("SRAStudy", "").strip()
        extra = xml_attrs.get(run_acc, {})
        gse = gse_map.get(bp) or gse_map.get(srp) or ""
        out.append(
            {
                "cohort_role": cohort_role,
                "run_accession": run_acc,
                "bioproject": bp,
                "sra_study": srp,
                "gse_accession": gse,
                "experiment_accession": r.get("Experiment", "").strip(),
                "sample_accession": r.get("Sample", "").strip(),
                "biosample": r.get("BioSample", "").strip(),
                "library_strategy": r.get("LibraryStrategy", "").strip(),
                "library_source": r.get("LibrarySource", "").strip(),
                "library_selection": r.get("LibrarySelection", "").strip(),
                "library_layout": r.get("LibraryLayout", "").strip(),
                "platform": r.get("Platform", "").strip(),
                "model": r.get("Model", "").strip(),
                "spots": r.get("spots", "").strip(),
                "bases": r.get("bases", "").strip(),
                "avg_length": r.get("avgLength", "").strip(),
                "size_mb": r.get("size_MB", "").strip(),
                "release_date": r.get("ReleaseDate", "").strip(),
                "load_date": r.get("LoadDate", "").strip(),
                "scientific_name": r.get("ScientificName", "").strip(),
                "tax_id": r.get("TaxID", "").strip(),
                "tissue": extra.get("tissue", ""),
                "cell_line": extra.get("cell_line", ""),
                "treatment": extra.get("treatment", ""),
                "sample_title": extra.get("sample_title", ""),
                "sample_name": r.get("SampleName", "").strip(),
                "study_title": extra.get("study_title", ""),
                "reference_genome": ref_genome if r.get("TaxID", "").strip() == "10090" else "",
                "cellosaurus_id": cellosaurus_id if "cc531" not in cohort_role else "",
            }
        )
    return out


def main() -> int:
    parser = argparse.ArgumentParser(description="Fetch SRA, GEO, and reference metadata for mc38-check.")
    parser.add_argument("--out-dir", type=Path, default=Path("data"), help="Output directory for manifests.")
    parser.add_argument("--target-studies", type=int, default=80, help="Target count of 2024-2026 MC38 BioProjects.")
    parser.add_argument("--max-cohort-uids", type=int, default=900, help="Max SRA UIDs to pull for 2024-2026 MC38 search.")
    args = parser.parse_args()

    args.out_dir.mkdir(parents=True, exist_ok=True)
    last_call = [0.0]

    with httpx.Client(headers=DEFAULT_HEADERS, follow_redirects=True) as client:
        all_manifest_rows: list[dict[str, str]] = []
        seen_runs: set[str] = set()

        # 1. Anchor groups
        anchors = [
            ("fourth_tumor_study1", "PRJNA698537[BioProject]", {"PRJNA698537": "GSE165889", "SRP304099": "GSE165889"}),
            ("fourth_tumor_study2", "PRJNA1378553[BioProject]", {}),
            ("cc531_dmh_control", "SRR23694011[Accession] OR SRR23694012[Accession] OR SRR23694013[Accession]", {}),
        ]
        for role, term, gse_map in anchors:
            count, uids = esearch_uids(client, "sra", term, retmax=200, last_call=last_call)
            print(f"[anchor] {role}: count={count}, fetched_uids={len(uids)}", file=sys.stderr)
            runinfo = fetch_sra_runinfo(client, uids, last_call=last_call)
            xml_attrs = fetch_sra_xml_metadata(client, uids, last_call=last_call)
            rows = build_manifest_rows(role, runinfo, xml_attrs, gse_map=gse_map)
            for row in rows:
                if row["run_accession"] not in seen_runs:
                    seen_runs.add(row["run_accession"])
                    all_manifest_rows.append(row)

        # 2. Broad 2024-2026 MC38 RNA-seq / WES cohort (aiming for 50-100 BioProjects)
        cohort_term = (
            '("MC38"[All Fields] OR "MC-38"[All Fields]) '
            'AND "Mus musculus"[Organism] '
            'AND ("RNA-Seq"[Strategy] OR "WXS"[Strategy]) '
            'AND ("2024/01/01"[PDAT] : "2026/12/31"[PDAT])'
        )
        total_cohort, cohort_uids = esearch_uids(
            client, "sra", cohort_term, retmax=args.max_cohort_uids, last_call=last_call
        )
        print(
            f"[cohort] 2024-2026 MC38 RNA-Seq/WXS: total={total_cohort}, fetched_uids={len(cohort_uids)}",
            file=sys.stderr,
        )
        cohort_runinfo = fetch_sra_runinfo(client, cohort_uids, last_call=last_call)

        # Select runs from distinct BioProjects (excluding already-captured anchor BioProjects)
        # Keep up to 3 representative runs per BioProject once we pass target_studies, or all runs for the first target_studies BioProjects up to a clean cap.
        anchor_bps = {"PRJNA698537", "PRJNA1378553"}
        selected_bps: dict[str, list[dict[str, str]]] = {}
        for r in cohort_runinfo:
            bp = (r.get("BioProject") or "").strip()
            run_acc = (r.get("Run") or "").strip()
            if not bp or bp in anchor_bps or run_acc in seen_runs:
                continue
            bucket = selected_bps.setdefault(bp, [])
            if len(bucket) < 3:
                bucket.append(r)

        # Trim to at most max(target_studies, 100) BioProjects if there are more, keeping all if <= 100
        bp_keys = list(selected_bps.keys())[: max(args.target_studies, 100)]
        selected_runinfo: list[dict[str, str]] = []
        selected_exps: set[str] = set()
        for bp in bp_keys:
            for r in selected_bps[bp]:
                selected_runinfo.append(r)
                if r.get("Experiment"):
                    selected_exps.add(r["Experiment"].strip())

        print(
            f"[cohort] Selected {len(selected_runinfo)} runs across {len(bp_keys)} distinct BioProjects",
            file=sys.stderr,
        )

        # Map selected run accessions back to SRA UIDs? Better: query SRA XML by experiment accession or UID batch.
        # Since cohort_uids correspond to cohort_runinfo, let's fetch XML for the subset of UIDs matching selected runs if small,
        # or resolve via esearch on selected experiments in chunks of 40.
        selected_xml_attrs: dict[str, dict[str, str]] = {}
        exp_list = sorted(selected_exps)
        for i in range(0, len(exp_list), 35):
            chunk = exp_list[i : i + 35]
            q = " OR ".join(f"{e}[Accession]" for e in chunk)
            _, sub_uids = esearch_uids(client, "sra", q, retmax=200, last_call=last_call)
            if sub_uids:
                selected_xml_attrs.update(fetch_sra_xml_metadata(client, sub_uids, last_call=last_call))

        cohort_rows = build_manifest_rows("mc38_2024_2026_cohort", selected_runinfo, selected_xml_attrs)
        for row in cohort_rows:
            if row["run_accession"] not in seen_runs:
                seen_runs.add(row["run_accession"])
                all_manifest_rows.append(row)

        manifest_path = args.out_dir / "anchor_manifest.csv"
        with manifest_path.open("w", newline="", encoding="utf-8") as fh:
            writer = csv.DictWriter(fh, fieldnames=MANIFEST_COLUMNS)
            writer.writeheader()
            writer.writerows(all_manifest_rows)
        print(f"[write] {manifest_path} ({len(all_manifest_rows)} runs)", file=sys.stderr)

        # 3. GEO expression array comparators + GSE165889
        geo_data: dict[str, Any] = {}
        for gse in ("GSE165889", "GSE203597", "GSE25192"):
            geo_data[gse] = fetch_geo_series(client, gse, last_call=last_call)
            print(f"[geo] {gse}: {geo_data[gse].get('sample_count', 0)} samples", file=sys.stderr)
        geo_path = args.out_dir / "geo_comparators.json"
        geo_path.write_text(json.dumps(geo_data, indent=2), encoding="utf-8")
        print(f"[write] {geo_path}", file=sys.stderr)

        # 4. Reference records (GRCm39 + Cellosaurus CVCL_B288)
        refs = fetch_reference_records(client, last_call=last_call)
        refs["cohort_summary"] = {
            "total_sra_hits_2024_2026": total_cohort,
            "fetched_cohort_uids": len(cohort_uids),
            "manifest_total_runs": len(all_manifest_rows),
            "manifest_2024_2026_bioprojects": len(bp_keys),
        }
        ref_path = args.out_dir / "reference_records.json"
        ref_path.write_text(json.dumps(refs, indent=2), encoding="utf-8")
        print(f"[write] {ref_path}", file=sys.stderr)

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
