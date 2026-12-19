#!/usr/bin/env python3
"""Bounded laptop-scale FASTQ slice fetcher via ENA HTTPS streaming.

Streams only the first `--max-reads` (default 500,000) reads from ENA's gzipped
FASTQ endpoint without downloading multi-gigabyte full runs or BAMs.
"""

from __future__ import annotations

import argparse
import gzip
import json
import sys
import zlib
from pathlib import Path

import httpx

ENA_FILEREPORT = "https://www.ebi.ac.uk/ena/portal/api/filereport"
HEADERS = {"User-Agent": "mc38-check/0.2 (bounded-slice-streamer)"}


def get_ena_fastq_urls(accession: str, timeout: float = 20.0) -> list[str]:
    resp = httpx.get(
        ENA_FILEREPORT,
        params={
            "accession": accession,
            "result": "read_run",
            "fields": "run_accession,fastq_ftp,fastq_bytes,read_count",
            "format": "json",
        },
        headers=HEADERS,
        timeout=timeout,
    )
    resp.raise_for_status()
    if not resp.text.strip():
        return []
    rows = resp.json()
    if not rows:
        return []
    ftp_field = (rows[0].get("fastq_ftp") or "").strip()
    if not ftp_field:
        return []
    return ["https://" + u.strip() for u in ftp_field.split(";") if u.strip()]


def fetch_bounded_fastq_slice(
    accession: str,
    out_fastq_gz: Path,
    max_reads: int = 150_000,
    timeout: float = 25.0,
    retries: int = 3,
) -> dict[str, int | str]:
    """Stream up to `max_reads` from ENA and save to `out_fastq_gz` with retry/partial recovery."""
    urls = get_ena_fastq_urls(accession)
    if not urls:
        raise RuntimeError(f"No ENA FASTQ URL available for {accession}")

    url = urls[0]
    out_fastq_gz.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = out_fastq_gz.with_suffix(".tmp.gz")

    last_err: Exception | None = None
    for attempt in range(retries):
        dec = zlib.decompressobj(16 + zlib.MAX_WBITS)
        buf = b""
        reads_written = 0
        bytes_downloaded = 0
        record_lines: list[bytes] = []
        try:
            http_timeout = httpx.Timeout(15.0, read=timeout)
            with httpx.stream("GET", url, headers=HEADERS, timeout=http_timeout, follow_redirects=True) as resp:
                resp.raise_for_status()
                with gzip.open(tmp_path, "wb", compresslevel=1) as gz_out:
                    for chunk in resp.iter_bytes(chunk_size=65536):
                        bytes_downloaded += len(chunk)
                        buf += dec.decompress(chunk)
                        while True:
                            nl = buf.find(b"\n")
                            if nl < 0:
                                break
                            line = buf[: nl + 1]
                            buf = buf[nl + 1 :]
                            record_lines.append(line)
                            if len(record_lines) == 4:
                                gz_out.writelines(record_lines)
                                record_lines.clear()
                                reads_written += 1
                                if reads_written >= max_reads:
                                    break
                        if reads_written >= max_reads:
                            break

                    if reads_written < max_reads:
                        tail = dec.flush()
                        if tail:
                            buf += tail
                        for line in buf.splitlines(keepends=True):
                            record_lines.append(line)
                            if len(record_lines) == 4:
                                gz_out.writelines(record_lines)
                                record_lines.clear()
                                reads_written += 1
                                if reads_written >= max_reads:
                                    break
            tmp_path.replace(out_fastq_gz)
            return {
                "accession": accession,
                "url": url,
                "reads_written": reads_written,
                "bytes_downloaded": bytes_downloaded,
                "slice_bytes": out_fastq_gz.stat().st_size,
            }
        except Exception as exc:
            last_err = exc
            # If we already captured >= 60,000 clean reads before socket drop, keep valid records
            if tmp_path.exists() and reads_written >= 60_000:
                lines_ok: list[bytes] = []
                with gzip.open(tmp_path, "rb") as gzi:
                    try:
                        for l in gzi:
                            lines_ok.append(l)
                    except EOFError:
                        pass
                n_clean = len(lines_ok) // 4
                if n_clean >= 60_000:
                    with gzip.open(out_fastq_gz, "wb", compresslevel=1) as gzo:
                        gzo.writelines(lines_ok[: n_clean * 4])
                    tmp_path.unlink(missing_ok=True)
                    return {
                        "accession": accession,
                        "url": url,
                        "reads_written": n_clean,
                        "bytes_downloaded": bytes_downloaded,
                        "slice_bytes": out_fastq_gz.stat().st_size,
                        "partial_recovered": True,
                    }
            tmp_path.unlink(missing_ok=True)
            if attempt < retries - 1:
                import time
                time.sleep(2.0 * (attempt + 1))

    raise RuntimeError(f"Failed streaming {accession}: {last_err}")


def main() -> int:
    parser = argparse.ArgumentParser(description="Fetch a bounded FASTQ.gz slice from ENA.")
    parser.add_argument("accession", help="SRA/ENA run accession (e.g., SRR13594944)")
    parser.add_argument("--out", type=Path, required=True, help="Output .fastq.gz path")
    parser.add_argument("--max-reads", type=int, default=500_000, help="Max reads to stream")
    args = parser.parse_args()

    info = fetch_bounded_fastq_slice(args.accession, args.out, max_reads=args.max_reads)
    print(json.dumps(info, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
