# Feedback Submission Draft — Claude Conjectures #290

**Verdict:** Independent computational support for Limitations 1 and 3, partial/low-n replication for Limitation 2, and concrete SRA metadata caveats for downstream MC38 audits.

**Target Conjecture:** https://conjectures.claude.com/genome-gazing/290  
**Repository:** https://github.com/Rahul-Gonal/mc38-check  
- **Date:** December 2026
- **Version / Commit:** `5d0abfd`
- **Reproduce:** `python3 -m unittest discover -s tests -v` and `./mc38-check data/slices/SRR13594944_slice.fastq.gz` (full run-level results in `data/pilot_classifications.csv`).

---

## Summary of Independent Computational Audit (`mc38-check`)

We built **`mc38-check`**, an independent, laptop-scale C++20/Python k-mer classifier and transcript-pileup auditor, to stress-test Limitations 1–3 and cohort generalization of Conjecture #290 using bounded RNA-Seq slices (`60k–150k` reads/run, `353.55 MB` total across **44 runs** + 1 normal Blood control).

### Key Findings

1. **Strict Filtering Did Not Hide Shared Founders (Limitation 1):** Across 148 canonical mouse RefSeq mRNAs, relaxing variant calls (`depth >= 2, alt >= 2`) produced `0` shared non-paralog cancer drivers across Groups A, B, and Fourth; the 7 variants reaching `>= 50%` across groups were all `Tuba1b` multi-copy paralog calls, alongside `Rpa1:2350:A>G` (confirmed A-to-I RNA editing in `14/15` pooled Fourth reads and `7/12` pooled Tumor B reads).
2. **Non-Circular Intestinal vs. Mesenchymal Expression & *In Vitro* Control (Limitation 3):** Using a 17-gene panel (`3,400` unique 27-mer probes from RefSeq CDS with **zero** selection against A/B/C), Fourth Tumor (`PRJNA698537`, `n=9`; `PRJNA1378553`, `n=5` tumor-only after excluding `34` `Blood` runs) expressed **~36–40× higher** colonic epithelial markers (`0.0365` and `0.0353` HK-normalized mean, driven by `Epcam`, `Gpa33`, `Axin2`) than Tumor A (`0.0009`, `n=7`) and Tumor B (`0.0010`, `n=15`). Crucially, separating **pure *in vitro* cultures** from *in vivo* tumors showed that **`Vim` is tumor-intrinsic** (`1.000` in *in vitro* A, `n=3`; `1.091` in *in vitro* B, `n=6`; with `Epcam = Gpa33 = Axin2 = 0.000`, vs. `0.100`/`0.051` in *in vivo* Fourth), whereas **`Col1a1`, `Col1a2`, `Dcn`, and `Thy1` are strongly inflated by *in vivo* host stroma** (e.g., Tumor B `Col1a1` drops from `0.151` *in vivo* to `0.012` *in vitro*; `Dcn` drops `0.149 → 0.024`; `Thy1` drops `0.043 → 0.000`).
3. **Mutational Spectra & Germline Dilution (Limitation 2):** Subtracting normal C57BL/6 `Blood` (`SRR36390768`) and restricting to clonal group-private SNVs (`>= 2` studies) yielded `60.0% C>A` (95% CI `[23.1–88.2%]`, `3:0` coding `G>T:C>A`) in Tumor A (`n=5`) vs. `75.0% C>T` (`[50.5–89.8%]`, `6.2% C>A`) in Fourth Tumor (`n=16`). Unsubtracted single-run RNA-seq pools showed strong `T>C` editing/strain dilution (`29–40%`), confirming #290's warning about germline dilution (lowering `CC531` rat reads mapped to reference rat mRNAs to `17.8% C>T`).
4. **2024–2026 Cohort Classification & Data Hygiene Notes:**
   - On 12 held-out Fourth Tumor runs, `mc38-check` achieved **12/12 (100%)** accuracy.
   - Across **26 unseen 2024–2026 bulk MC38 BioProjects**, **15 (57.7%)** typed as **Tumor B**, **7 (26.9%)** as **Tumor A**, **0** as Tumor C or Fourth Tumor, and **4 (15.4%)** as **Unassigned** (including epithelial outlier `SRR40841911` / `PRJNA1534888`).
   - **Data note:** `PRJNA1378553` contains **34 `Blood`** runs alongside **35 `Tumour`** runs; SRA `"MC38"` searches also pull in `CMT93` (`ERR18000544` / `PRJEB127440`), sorted TAMs (`SRR39242170`), `CD45+` TILs, and 10x barcode R1 files. Filtering these metadata classes is essential for automated MC38 audits.

---

## Pilot Limitations

1. **Small clonal SNV counts & Tumor B spectrum caveat:** Clonal group-private variant counts are small (`n=5` A, `n=7` B, `n=16` Fourth), yielding wide 95% Wilson CIs. Tumor B's pilot point estimate (`42.9% C>T [15.8–75.0%]`, `14.3% C>A [2.6–51.3%]`) differs from #290's reported `46–57% C>A`, but the wide CI overlaps #290's range; this reflects shallow slice depth (`100k` reads across `148` mRNAs) and small `n=7`, **not** a refutation of #290.
2. ***In vitro* vs. *in vivo* mesenchymal signal:** Pure *in vitro* A/B cultures strongly retain `Vim` (`1.000`/`1.091` HK ratio) and lack `Epcam`/`Gpa33`/`Axin2` (`0.000`), but matrix/CAF genes (`Col1a1`, `Col1a2`, `Dcn`, `Thy1`) drop sharply *in vitro* and should not be interpreted as tumor-intrinsic sarcoma expression from bulk *in vivo* tumors alone. One run typed as `A` (`SRR39242170`) also carried TAM metadata and was isolated from pure tumor A *in vivo* averages.
3. **Tumor C (`MC38-FABF` / `KRAS G13R`) availability & rarity:** Raw `MC38-FABF` tumor FASTQs are not deposited in SRA, ENA, or BioSample (`Brennick et al. 2021` / `PRJNA681865` / `GSE162432` contains only BMDC scRNA-seq `SRR13176123–13176125`; `Agalioti et al. 2017` / `GSE130624` / `GSE93369` / `GSE93370` are microarrays with `0` SRA runs). In our 26 unseen 2024–2026 BioProjects, `0/26` carried `Kras_G13R` (consistent with #290's reported `4/126 = 3.2%` rarity, expecting `~0.8` studies).

---

## Audited Accessions Summary

| Cohort Role | BioProjects | Runs Audited | Primary Calls / Notes |
|---|---:|---:|---|
| Fourth Tumor Study 1 (`PRJNA698537` / `GSE165889`) | 1 | 9 | `9/9 Fourth`; *in vivo*; `1` seed training (`SRR13594944`) + `8` held-out (`Trp53 G263V` k-mer phased from `SRR13594948`); carries `Eef1a1:1242:G>A`, `Epcam/Gpa33/Axin2` |
| Fourth Tumor Study 2 (`PRJNA1378553`, tumor-only) | 1 | 5 (`+1 Blood ctrl`) | `5/5 Fourth`; *in vivo*; `1` seed training (`SRR36390740`) + `4` held-out (`34 Blood` runs excluded; `SRR36390768` used as normal control) |
| **Fourth Tumor Total** | **2** | **14** | **`14/14 Fourth` (2 seed training: `SRR13594944`, `SRR36390740` + 12 held-out)** |
| CC531 DMH Rat Control (`PRJNA940677`) | 1 | 3 | `SRR23694011–013`; *in vitro*; all `Unassigned` on mouse MC38 markers |
| CMT-93 Control (`PRJEB127440`) | 1 | 1 | `ERR18000544`; *in vitro*; `Epcam=0.123` HK ratio, `Unassigned` on MC38 markers |
| 2024–2026 Bulk MC38 Cohort | 26 | 26 | `15 Tumor B (57.7%)`, `7 Tumor A (26.9%)`, `4 Unassigned (15.4%)`, `0 Fourth`, `0 C` |

> Full per-run and per-BioProject calls for the 26 unseen 2024–2026 studies are in [`data/pilot_classifications.csv`](https://github.com/Rahul-Gonal/mc38-check/blob/main/data/pilot_classifications.csv) and [`data/pilot_audit_results.json`](https://github.com/Rahul-Gonal/mc38-check/blob/main/data/pilot_audit_results.json).
