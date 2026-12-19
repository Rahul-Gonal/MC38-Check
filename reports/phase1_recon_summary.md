# Phase 1 Reconnaissance Summary — mc38-check (Conjecture #290)

## Scope & Constraints
All Phase 1 data were collected via lightweight metadata queries (NCBI E-utilities, SRA RunInfo/XML, GEO SOFT, and Cellosaurus REST API) without downloading full BAMs or FASTQ datasets.

## 1. Anchor & Cohort Manifest (`data/anchor_manifest.csv`)
Total runs cataloged: **333 runs** across **92 distinct BioProjects**:

| Cohort Role | Runs | BioProjects | SRA Studies | Strategies | Library Layout | Total Spots | Total Bases | Release Date Range |
|---|---:|---:|---|---|---|---|---:|---|
| `fourth_tumor_study1` | 9 | 1 (`PRJNA698537`) | `SRP304099` (`GSE165889`) | RNA-Seq (9) | PAIRED (9) | 230,302,043 | 69,090,612,900 | 2021-02-02 |
| `fourth_tumor_study2` | 69 | 1 (`PRJNA1378553`) | `SRP653953` | RNA-Seq (69) | PAIRED (69) | 3,918,723,503 | 1,175,617,050,900 | 2026-05-04 |
| `cc531_dmh_control` | 3 | 1 (`PRJNA940677`) | `SRP425480` | RNA-Seq (3) | PAIRED (3) | 143,732,915 | 43,407,340,330 | 2023-03-04 |
| `mc38_2024_2026_cohort` | 252 | 89 | 89 distinct studies | RNA-Seq (248), WXS (4) | PAIRED (223), SINGLE (29) | 34,036,455,759 | 6,597,389,353,174 | 2026-02-03 to 2026-12-15 |

Notes from SRA sample attributes:
- `PRJNA1378553` (`fourth_tumor_study2`) contains 69 runs spanning both MC38 tumor samples and non-tumor tissues (e.g., `Blood`), so Phase 2 k-mer/expression checks on `PRJNA1378553` should filter to MC38 tumor runs using `tissue`/`sample_title`.
- `cc531_dmh_control` (`SRR23694011`–`SRR23694013`) corresponds to `Rattus norvegicus` (`tax_id=10116`) DMH-induced colon carcinoma `CC-531` (`PRJNA940677` / `SRP425480`).
- The broader 2024–2026 SRA query returned **4,214** total hits (`total_sra_hits_2024_2026`), from which 252 representative runs across **89 distinct BioProjects** (up to 3 runs per BioProject) were recorded in `data/anchor_manifest.csv`.

## 2. Reference Records (`data/reference_records.json`)
- **Mouse reference assembly (`GRCm39`)**: `GCF_000001635.27` (GenBank `GCA_000001635.9`, UID `7358741`, release date `2020/07/21`, Chromosome level).
- **Cellosaurus MC-38**: `CVCL_B288`, category `Cancer cell line`, sex `Female`, primary names/synonyms including `MC-38`, `MCA-38`, `MC38`, `Mouse Colon 38`, `Colon 38`, `Colon38`, with `2` STR markers recorded.

## 3. Expression Array Comparators (`data/geo_comparators.json`)
- **`GSE165889`** (matched RNA-seq Fourth tumor Study 1, `GPL24247`, Public Feb 02 2021): 9 samples (`GSM5057361`–`GSM5057369`, MC38 tumors in C57BL/6).
- **`GSE203597`** (expression array comparator matched to Fourth tumor, `GPL21163`, Public Jun 13 2022): 8 samples (`MC38-WT` subcutaneous colon cancer cells).
- **`GSE25192`** (Yale Colon 38 stock array, `GPL11174`, Public Oct 22 2011): 111 samples (C57Bl/6 female Colon 38 tumor series with pooled normal tissue reference).

## 4. Verification
- `bin/kmer_index` compiled cleanly with `clang++ -std=c++20 -O3 -Wall -Wextra -Werror` and `g++ -std=c++20 -O3 -Wall -Wextra -Werror`.
- All 8 unit and synthetic fixture tests in `tests/test_mc38_check.py` passed (`Ran 8 tests in 0.020s, OK`).
