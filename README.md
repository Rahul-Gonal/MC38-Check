# mc38-check

A lightweight, laptop-scale command-line tool and independent computational audit for **[Claude Conjectures #290](https://conjectures.claude.com/genome-gazing/290)**: *"Public samples of the mouse cancer line MC38 may derive from at least four unrelated tumors."*

---

## The Problem (in Plain English)

**MC38** is one of the most widely used mouse "colon cancer" cell lines in cancer immunotherapy research. Textbooks trace all MC38 stocks back to a single 1975 colon tumor (**Colon 38**) created with a chemical called dimethylhydrazine.

Conjecture **#290** found that public DNA/RNA sequencing samples labeled "MC38" actually split into **four distinct tumor groups** (**A**, **B**, **C**, and a **Fourth Tumor**) that share almost no founding mutations and have different gene-expression profiles—meaning labs around the world may be running experiments on completely different tumors while thinking they are using the same one.

`mc38-check` lets anyone check which tumor group a public MC38 sample actually belongs to in seconds on a normal laptop, **without** downloading giant genome files.

---

## What Our Independent Audit Found

We tested **43 active bounded RNA-seq slices** (`345.90 MB`, plus 1 normal C57BL/6 Blood control, `8.23 MB` = **354.13 MB** active total; `SRR39242170` TAMs automatically excluded via `experiment_title`) using a C++20 27-mer matcher and transcript-pileup auditor:

1. **No hidden shared founding drivers (Limitation 1):** Even after relaxing variant filters (`depth >= 2, alt >= 2`), we found **0** shared non-paralog cancer drivers across Groups A, B, and Fourth. The only cross-group hits at `>= 50%` were **9** `Tuba1b` tubulin-paralog artifacts and (under relaxed `>= 2`-run sharing) the known `Rpa1:2350:A>G` RNA-editing site.
2. **Non-circular colon vs. mesenchymal expression (Limitation 3):** Using a fresh 17-gene panel (`3,400` RefSeq CDS 27-mers) built **without** filtering against A/B/C:
   * **Fourth Tumor** expressed **`~35–46×` higher** colon epithelial markers (`Epcam`, `Gpa33`, `Axin2`) than Groups A (`0.0008`, `n=6`) and B (`0.0010`, `n=15`).
   * Separating pure ***in vitro*** cultures from *in vivo* tumors showed that **`Vim`** is genuinely tumor-intrinsic in Groups A (`1.000`) and B (`1.091`) where colon markers are absent (`0.000`), while matrix/fibroblast genes (`Col1a1`, `Col1a2`, `Dcn`, `Thy1`) are strongly inflated by *in vivo* host stroma.
3. **Mutational spectra (Limitation 2):** After subtracting normal C57BL/6 Blood (`SRR36390768`), clonal group-private SNVs showed **60.0% `C>A`** in Tumor A (`n=5`) vs. **75.0% `C>T`** (`6.3% C>A`, half-up) in Fourth Tumor (`n=16`). (Tumor B's small `n=7` slice had a wide confidence interval and is flagged as a depth caveat in the report.)
4. **2024–2026 cohort check:**
   * **11/11 (100%)** held-out Fourth Tumor runs classified correctly (`3` training runs: `SRR13594944`, `SRR13594948`, `SRR36390740`).
   * Across **25 unseen 2024–2026 bulk MC38 BioProjects**: **15 (60.0%) Tumor B**, **6 (24.0%) Tumor A**, **0** Tumor C or Fourth, and **4 (16.0%) Unassigned**.
   * All negative controls (`CC531` rat 3/3, `CMT-93` 1/1) cleanly returned `Unassigned`.

---

## Quick Start

### 1. Build the C++20 k-mer matcher

```bash
clang++ -std=c++20 -O3 -Wall -Wextra -Werror src/kmer_index.cpp -o bin/kmer_index
```

### 2. Set up the Python environment

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install httpx playwright  # core CLI uses stdlib + httpx for ENA streaming; playwright for SVG->PNG plots
```

### 3. Run `mc38-check` on a sample

You can pass a local `.fastq`/`.fasta` (plain or `.gz`), stdin (`-`), or an SRA/ENA accession:

```bash
# SRA accession (streams a bounded slice, default 1,000,000 reads; data/slices/ is gitignored)
./mc38-check SRR13594944 --max-reads 100000

# Local file (if you have downloaded or cached a FASTQ/FASTA slice)
./mc38-check path/to/sample.fastq.gz
```

Example output:

```text
Predicted Group: Fourth [high_confidence] (8/11 Fourth markers, 116 hits, Intest/Mesench = 3.09x)
```

### 4. Run the unit tests

```bash
.venv/bin/python -m unittest discover -s tests -v
```

---

## Repository Structure

```text
mc38-check/
├── mc38-check                  # Main CLI wrapper
├── src/
│   ├── mc38_check.py           # CLI logic & scoring
│   ├── kmer_index.cpp          # Fast C++20 canonical 25–31 bp k-mer matcher
│   ├── transcript_pileup.cpp   # Bounded transcript pileup engine
│   ├── audit_spectra.py        # SBS6 spectra, Wilson CIs, cosine similarity
│   ├── build_gene_panel.py     # Non-circular 17-gene RefSeq 27-mer panel builder
│   ├── build_seed_markers.py   # Phased 27-mer tumor-group marker builder
│   ├── filter_manifest.py      # Separates tumor bulk runs from Blood/TIL/10x noise
│   └── fetch_sra_meta.py       # NCBI E-utilities, GEO, and Cellosaurus metadata fetcher
├── data/                       # Compact manifests, marker tables, and JSON/CSV results
│   └── slices/                 # (gitignored) temporary bounded FASTQ slices
├── reports/
│   ├── phase1_recon_summary.md # Phase 1 metadata reconnaissance
│   ├── phase2_audit_report.md  # Full audit methodology & findings
│   └── figures/                # Summary plots (PNG + SVG)
├── tests/                      # Unit tests with synthetic FASTQ fixtures
└── FEEDBACK_SUBMISSION.md      # Summary ready for Claude Conjectures #290 feedback
```

---

## Key Limitations to Know

* **Small SNV counts:** Clonal group-private mutation counts are small (`n=5` A, `n=7` B, `n=16` Fourth) due to bounded slice depths across 148 mRNAs.
* **Tumor C (`MC38-FABF` / `KRAS G13R`)**: No public raw tumor FASTQs are available in SRA/ENA for this rare group (\~3.2% of studies in #290), so `0/25` unseen studies matched C.
* **SRA metadata noise:** Searches for `"MC38"` often pull in non-tumor samples (e.g., 34 `Blood` runs in `PRJNA1378553`, sorted TAMs, `CD45+` immune cells, `CMT-93`, and 10x barcode reads). Always filter to bulk tumor runs before running audits.

---

## Citation & Links

* **Conjecture #290:** https://conjectures.claude.com/genome-gazing/290
* **Reference Genome:** Mouse `GRCm39` (`GCF_000001635.27`)
* **Cell Line Record:** Cellosaurus `MC-38` (`CVCL_B288`)
* **License:** MIT
