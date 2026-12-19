# mc38-check

Independent, laptop-scale computational audit & lightweight k-mer classifier for **Claude Conjectures #290**:  
> *"Public samples of the mouse cancer line MC38 may derive from at least four unrelated tumors"*  
> Target URL: https://conjectures.claude.com/genome-gazing/290

## Repository Layout

- `mc38-check` & `src/mc38_check.py` — Lightweight CLI classifier accepting local FASTQ/FASTA (`.gz` supported), stdin (`-`), or an SRA/ENA accession (`SRR*`/`ERR*`/`DRR*`, bounded streaming via `--max-reads`, default `1,000,000`).
- `src/kmer_index.cpp` — Modern C++20 canonical 25–31 bp k-mer matcher, marker scorer, and Jaccard comparator.
- `src/transcript_pileup.cpp` — C++20 k-mer-seeded ungapped mRNA pileup engine for unfiltered & filtered SNV discovery and coding-strand spectra.
- `src/audit_spectra.py` — SBS6 spectrum builder, Wilson & bootstrap 95% confidence intervals, transcriptional strand bias (`G>T` vs `C>A`), and cross-group variant sharing audit.
- `src/fetch_sra_meta.py`, `src/filter_manifest.py`, `src/select_pilot_runs.py` — NCBI E-utilities, SRA RunInfo/XML, GEO SOFT, and Cellosaurus metadata reconnaissance + tumor-only filtering.
- `src/build_gene_panel.py`, `src/expand_pileup_panel.py`, `src/fetch_rat_panel.py`, `src/build_seed_markers.py` — Non-circular RefSeq panel and codon-verified marker builders.
- `src/stream_sra_slice.py`, `src/fetch_pilot_slices.py`, `src/run_pilot_pileup.py`, `src/audit_pilot_cohort.py`, `src/make_figures.py` — Bounded ENA slice streaming, pilot audit, and SVG/PNG figure generators.
- `data/` — Committed manifests, RefSeq panels, and compact audit outputs (`data/slices/` and raw FASTQs are gitignored).
- `reports/` — [Phase 1 Recon Summary](reports/phase1_recon_summary.md), [Phase 2–3 Audit Report](reports/phase2_audit_report.md), and `reports/figures/` (PNG + SVG).
- `FEEDBACK_SUBMISSION.md` — Ready-to-paste summary for Claude Conjectures #290 feedback.
- `tests/` — Unit tests & synthetic FASTQ/CLI fixture suite.

## Reproduction Commands (macOS / Apple Silicon)

### 1. Compile the C++20 binaries
```bash
clang++ -std=c++20 -O3 -Wall -Wextra -Werror src/kmer_index.cpp -o bin/kmer_index
clang++ -std=c++20 -O3 -Wall -Wextra -Werror src/transcript_pileup.cpp -o bin/transcript_pileup
```

### 2. Classify a sample with `mc38-check`
```bash
# Local FASTQ or FASTQ.gz
./mc38-check path/to/sample.fastq.gz --max-reads 500000

# Bounded live ENA stream from SRA accession (no full BAM/FASTQ download)
./mc38-check SRR13594944 --max-reads 200000 --json-out sample_report.json

# Stdin stream
gzip -dc sample.fastq.gz | ./mc38-check - --max-reads 200000
```

### 3. Run full Phase 1–3 tests & audit pipeline
```bash
# Unit & synthetic CLI fixture tests
../.venv/bin/python -m unittest discover -s tests -v

# Metadata recon & tumor-only filtering
../.venv/bin/python src/fetch_sra_meta.py --out-dir data
../.venv/bin/python src/filter_manifest.py

# Build non-circular expression & pileup panels
../.venv/bin/python src/build_gene_panel.py
../.venv/bin/python src/expand_pileup_panel.py
../.venv/bin/python src/fetch_rat_panel.py
../.venv/bin/python src/build_seed_markers.py

# Stream bounded pilot slices & run full audit + figures
../.venv/bin/python src/fetch_pilot_slices.py
../.venv/bin/python src/run_pilot_pileup.py
../.venv/bin/python src/audit_pilot_cohort.py
../.venv/bin/python src/make_figures.py
```
