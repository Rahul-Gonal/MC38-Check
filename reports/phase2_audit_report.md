# Phase 2–3 Independent Audit Report — `mc38-check` (Conjecture #290)

**Target conjecture:** [Claude Conjectures #290](https://conjectures.claude.com/genome-gazing/290) — *"Public samples of the mouse cancer line MC38 may derive from at least four unrelated tumors"*  
**Compute scope:** Laptop-scale audit (MacBook Air, Apple Silicon) using bounded ENA HTTPS FASTQ slices (`60,000–150,000` reads/run; **345.90 MB** across 43 active pilot runs + **8.23 MB** Blood control slice = **354.13 MB** active total; zero full BAM/SRA downloads).

---

## 1. Sample Selection, Tumor Filtering & Slice Depths

From [anchor_manifest.csv](../data/anchor_manifest.csv) (**333 runs**, **92 BioProjects**), [filter_manifest.py](../src/filter_manifest.py) filtered out **135 non-tumor / non-bulk runs** recorded in [excluded_non_tumor_runs.csv](../data/excluded_non_tumor_runs.csv) (including `experiment_title` lookup from [pilot_sra_xml_full.json](../data/pilot_sra_xml_full.json)):
- **34 `Blood` runs** from `PRJNA1378553` (`non_tumor_tissue:Blood`, retaining 35 `Tumour` / `MC38` runs)
- **68** sorted-immune / non-bulk tissue runs (`CD45+`, `macrophage` incl. `SRR39242170` via `experiment_title`, `BMDM`, `lymph node`, `myeloid`, `skeletal muscle`, `CT26`, etc.)
- **15** short-read / 10x barcode R1 runs (`avg_length < 90 bp`)
- **14** scRNA-seq / Antibody Capture / `CMT93` studies
- **4** non-RNA-Seq (`WXS`) runs

From the **198** eligible bulk RNA-Seq runs, [audit_pilot_cohort.py](../src/audit_pilot_cohort.py) applies [excluded_non_tumor_runs.csv](../data/excluded_non_tumor_runs.csv) to [pilot_panel.csv](../data/pilot_panel.csv) and audits **43 active bounded-slice runs** (plus 1 normal Blood control; `SRR39242170` is excluded automatically at manifest stage):
- **Fourth Tumor Study 1 (`PRJNA698537` / `GSE165889`):** all **9** tumor runs (`SRR13594944`–`SRR13594952`, `89,540–150,000` reads/run; **2** marker-training runs: `SRR13594944`, `SRR13594948` + **7** held-out)
- **Fourth Tumor Study 2 (`PRJNA1378553`):** **5** verified Vehicle `Tumour` runs (`SRR36390739`–`SRR36390743`, `65,732–150,000` reads/run; **1** training run: `SRR36390740` + **4** held-out; `Blood` runs strictly excluded)
- **CC531 DMH Rat Colon Control (`PRJNA940677`):** all **3** runs (`SRR23694011`–`SRR23694013`, `66,504–150,000` reads/run)
- **CMT-93 Mouse Rectal Control (`PRJEB127440`):** **1** run (`ERR18000544`, `62,510` reads; retained explicitly as a negative control)
- **Unseen 2024–2026 MC38 Cohort:** **25** distinct BioProjects (`1` bulk paired-end RNA-Seq run/BioProject, `60,348–100,000` reads/run; **22** held-out + **3** training: `SRR37568563`, `DRR1118894`, `SRR39727630`)
- **Normal C57BL/6 Blood Subtraction Control (`PRJNA1378553`):** `SRR36390768` (`100,000` reads; `36` baseline germline/editing variants subtracted during clonal spectrum audit)

---

## 2. Side-by-Side Comparison: Conjecture #290 vs. Independent `mc38-check` Audit

| #290 Claim / Limitation | Independent `mc38-check` Method | Observed Result | Verdict |
|---|---|---|---|
| **Limitation 1:** Unfiltered variant calling might reveal shared founding mutations across A, B, C, Fourth | `bin/transcript_pileup` across **148 mouse RefSeq mRNAs** (`min_depth >= 2, min_alt >= 2` unfiltered vs. `depth >= 4, VAF >= 0.25` non-paralog filtered) | Filtered non-paralog sharing (`>= 50%` per group): **0** variants. Unfiltered (`>= 50%`): **9** variants, **all 9 in `Tuba1b`** (multi-copy tubulin paralogs; `Tuba1b:481:T>C` and `Tuba1b:688:C>T` moved from `3/7` to `3/6 = 50.0%` in A after excluding `SRR39242170`). Relaxed unfiltered (`>= 2` runs in `>= 2` groups): **25** variants including `Rpa1:2350:A>G` RNA-editing (`2` Fourth, `2` B) + `Tuba1b`/`Rps6`/`B2m` paralog/strain sites; **0** shared cancer drivers. | **Confirms #290:** Relaxing filters adds paralog & `Rpa1` A>I editing noise, not shared tumor founders. |
| **Limitation 2:** C>A (MCA-like) in A–C vs. C>T (DMH-like) in Fourth; spectra may be diluted by germline/editing | `audit_spectra.py` on **all slice SNVs** vs. **Blood-subtracted clonal group-private SNVs** (`>= 2` runs/group) + `CC531` mapped to 103 rat RefSeq mRNAs | **Clonal group-private:** Tumor A (`n=5`) **60.0% C>A** `[23.1–88.2%]`, **0.0% C>T**, `3:0` coding `G>T:C>A`; Fourth (`n=16`) **75.0% C>T** `[50.5–89.8%]`, **6.3% C>A** (`1/16 = 6.25%`, half-up); Tumor B (`n=7`) **14.3% C>A** `[2.6–51.3%]`, **42.9% C>T** `[15.8–75.0%]` (plus `Kras G12C` & `Trp53 R245L` `G>T` in pooled B). **All slice SNVs (unsubtracted):** `T>C` editing/germline (29–40%) dilutes `C>A` to `8.2%` in A (`n=85`, `cos=0.973`) and `10.9%` in B (`n=238`, `cos=0.964`), and `C>T` to `17.8%` in `CC531` (`n=73`) vs `30.8%` in Fourth (`n=182`, `cos=0.926`). | **Refines & Quantifies #290:** Clonal Tumor A (`60.0% C>A`) & Fourth (`75.0% C>T`) match #290, while unsubtracted pools quantify how strongly strain SNPs + ADAR `T>C` editing dilute RNA-seq spectra. |
| **Limitation 3:** #290's 877-seq intestinal panel was partly selected for absence in A/B/C | **Non-circular 17-gene 27-mer panel** (`3,400` probes, `200`/gene) from canonical RefSeq CDS (`Epcam, Gpa33, Axin2, Vil1, Cdh17, Lgals4, Hnf4a` vs. `Col1a1, Col1a2, Vim, Fn1, Thy1, Dcn` vs. `Actb, Gapdh, Hprt, Rpl13a`) normalized to HK median | **Fourth Study 1 (`n=9`) & Study 2 (`n=5`):** intestinal mean HK ratio **`0.0365`** & **`0.0353`** (`Epcam` 0.149/0.110, `Gpa33` 0.036/0.054, `Axin2` 0.068/0.083; `Intest/Mesench = 1.11x, 1.29x`). **Tumor A (`n=6`) & Tumor B (`n=15`):** intestinal HK ratio **`0.0008`** & **`0.0010`** (**~35–46× lower** than Fourth!) vs. mesenchymal HK ratio **`0.2003`** (`Vim=0.886`) & **`0.2752`** (`Vim=1.238`, `Intest/Mesench = 0.00x`). | **Refutes circularity concern & supports mesenchymal hypothesis:** Even without A/B/C exclusion filtering, A & B strongly express `Vim/Col1a1/Fn1` (~250–275× over intestinal) and virtually zero `Epcam/Gpa33/Axin2`. |
| **Cohort Generalization & Non-Circular Classification** | Classification markers built from `SRR37568563` (A, carrying `Adpgk R304M`), 2 B runs (`DRR1118894`, `SRR39727630`), 3 Fourth runs (`SRR13594944`, `SRR13594948`, `SRR36390740`), and `Kras G13R` (C); evaluated on held-out runs | **Fourth held-out (`n=11`):** **11/11 (`100%`)** classified `Fourth` (`high_confidence`). **Unseen 2024–2026 BioProjects (`n=25` total / `22` held-out):** **`B` = 15 (60.0%)**, **`A` = 6 (24.0%)**, **`Unassigned` = 4 (16.0%)**, **`C` = 0**, **`Fourth` = 0**. Controls (`CC531` `3/3`, `CMT-93` `1/1`) correctly classified `Unassigned` (`low_marker_signal`). | **Confirms #290:** Tumors A & B dominate modern MC38 studies; Fourth tumor is absent across 25 unseen 2024–2026 BioProjects; notable outlier `SRR40841911` (`PRJNA1534888`) expresses `Epcam`/`Gpa33` (`0.0154` HK ratio) with distinct polymorphisms and zero A/B/Fourth markers. |

*Provenance note:* Two non-classifying `Shared_Editing` probes (`Rpa1_edit_2350_G`, `Rpa1_edit_2781_G`) were phased from `SRR13594946` and `SRR13594947`; `classify_tumor_sample` places `Shared_Editing` outside tumor-group scoring, so they play zero role in group classification.

---

## 3. *In Vitro* vs. *In Vivo* Stroma Check & Tumor C Recon

### A. Separating Cultured *In Vitro* Cells from *In Vivo* Tumors (Mesenchymal Stroma Control)

Using full NCBI SRA XML sample attributes ([pilot_sra_xml_full.json](../data/pilot_sra_xml_full.json) and [invitro_vs_invivo_expression.json](../data/invitro_vs_invivo_expression.json)), every active pilot run was classified as *in vitro* culture vs. *in vivo* tumor/tissue. Note that `SRR39242170` (`"Tumor-associated macrophages, BCG treated, MC38 model"`, previously typed `A`) is now **automatically excluded at the manifest stage** via `experiment_title` (`non_bulk_mc38_keyword:macrophage`) in [filter_manifest.py](../src/filter_manifest.py) and removed from all active cohort totals.

| Group | Context | n | Intest HK | Mesench HK | `Epcam` | `Gpa33` | `Axin2` | `Col1a1` | `Col1a2` | `Vim` | `Fn1` | `Thy1` | `Dcn` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **A** | `in_vitro` | 3 | 0.0010 | 0.2010 | 0.000 | 0.000 | 0.000 | 0.024 | 0.012 | **1.000** | 0.121 | 0.006 | 0.043 |
| **A** | `in_vivo` | 3 | 0.0006 | 0.1996 | 0.002 | 0.000 | 0.000 | 0.036 | 0.032 | **0.772** | 0.176 | 0.011 | 0.172 |
| **B** | `in_vitro` | 6 | 0.0001 | 0.2073 | 0.000 | 0.000 | 0.000 | 0.012 | 0.055 | **1.091** | 0.062 | 0.000 | 0.024 |
| **B** | `in_vivo` | 9 | 0.0017 | 0.3204 | 0.001 | 0.001 | 0.000 | **0.151** | **0.141** | **1.335** | 0.103 | 0.043 | **0.149** |
| **Fourth (2021)** | `in_vivo` | 9 | **0.0365** | 0.0328 | **0.149** | **0.036** | **0.068** | 0.030 | 0.022 | 0.100 | 0.018 | 0.024 | 0.004 |
| **Fourth (2026)** | `in_vivo` | 5 | **0.0353** | 0.0273 | **0.110** | **0.054** | **0.083** | 0.041 | 0.031 | 0.051 | 0.033 | 0.004 | 0.004 |
| **CMT-93 Ctrl** | `in_vitro` | 1 | 0.0272 | 0.1053 | 0.123 | 0.023 | 0.000 | 0.001 | 0.000 | 0.476 | 0.155 | 0.000 | 0.000 |
| **CC531 DMH** | `in_vitro` | 3 | 0.0247 | 0.0651 | 0.152 | 0.000 | 0.004 | 0.000 | 0.000 | 0.077 | 0.313 | 0.000 | 0.000 |
| **Unassigned** | `in_vitro` | 2 | 0.0077 | 0.1683 | 0.033 | 0.021 | 0.000 | 0.026 | 0.000 | 0.890 | 0.088 | 0.000 | 0.006 |
| **Unassigned** | `in_vivo` | 2 | 0.0000 | 0.5987 | 0.000 | 0.000 | 0.000 | 0.208 | 0.539 | 1.979 | 0.146 | 0.211 | 0.509 |

**Interpretation:**
- **`Vim` is genuinely tumor-intrinsic:** In pure *in vitro* culture (zero host mouse fibroblasts), **Tumor A (`n=3`)** and **Tumor B (`n=6`)** maintain `Vim` at **`1.000`** (`0.778–1.249`) and **`1.091`** (`0.660–1.747`) HK ratio — **10–21× higher** than *in vivo* Fourth Tumor (`0.100`/`0.051`) — while `Epcam`, `Gpa33`, and `Axin2` are all **`0.000`**.
- **Matrix/CAF markers are heavily inflated by *in vivo* host stroma:** Comparing *in vivo* vs. *in vitro* Tumor B, `Col1a1` drops **12.6×** (`0.151 → 0.012`), `Dcn` drops **6.2×** (`0.149 → 0.024`), `Col1a2` drops **2.6×** (`0.141 → 0.055`), and `Thy1` drops from `0.043 → 0.000`. In 2 of 3 pure *in vitro* Tumor A lines (`SRR37369568`, `SRR37568563`), `Col1a1 = Col1a2 = Thy1 = 0.000` (only `SRR37848866`, LKB1-KO, showed `Col1a1=0.0726, Fn1=0.2602`). Bulk *in vivo* `Col1a1`/`Col1a2`/`Dcn`/`Thy1` scores therefore cannot be treated as tumor-intrinsic sarcoma markers without separating culture vs. tumor context.

### B. Tumor C (`MC38-FABF` / `KRAS G13R`) Public SRA Check

Full search details are saved in [tumor_c_sra_recon.json](../data/tumor_c_sra_recon.json):
- **Brennick et al. 2021 (`PMID: 33320837`, `doi:10.1172/JCI142823`, `MC38-FABF`):** Links to **`PRJNA681865` / `GSE162432`**, whose only 3 SRA runs are **BMDC scRNA-seq** (`SRR13176123`–`SRR13176125`: *Unpulsed*, *Fam171bMUT-pulsed*, and *Cd9MUT-pulsed* BMDCs). No raw `MC38-FABF` tumor RNA-seq or WES FASTQ is deposited in SRA, ENA, or BioSample (`0` hits); its 1,883-SNV exome list was released only as JCI supplemental material.
- **Agalioti et al. 2017 (`PMID: 28508873`) & related `Kras` GEO entries:** `GSE130624` (`PRJNA540827`, `GPL6246`/`GPL16570`), `GSE93369` (`PRJNA360820`), and `GSE93370` (`PRJNA360821`) are microarrays with **`0` SRA sequencing runs**.
- Broad SRA searches for `"MC38" AND "G13R"`, `"MC-38" AND "G13R"`, `"Kras G13R" AND MC38`, and `"Srivastava" AND "MC38"` returned **`0` SRA runs**. No public lightweight Tumor C raw FASTQ was available to slice.

## 4. Key Findings from Pooled & Per-Slice Audits

1. **Non-Circular Driver & Hotspot Confirmation:**
   - **Tumor A** (`SRR37568563`): carried canonical `Adpgk R304M` plus clonal `G>T` (`C>A`) coding-strand SNVs (`Npm1:576:G>T`, `Ppia:529:G>T`, `Hnrnpu:3151:G>T`, `Srsf2:491:G>T`).
   - **Tumor B** (12-slice pooled pileup): carried `Kras G12C` (`pos 236 G>T`, `3/4`), `Trp53 R245L` (`pos 847 G>T`, `5/13`), `Trp53 L108P` (`pos 436 T>C`, `3/7`), `Apc L2085P` missense (`pos 6466/6467`), and cis-phased `Hspa8:553+556` (`12/15` B runs).
   - **Fourth Tumor** (14-slice pooled pileup): carried `Trp53 G263V` (`pos 901 G>T`, `12/15`, observed in both Study 1 `PRJNA698537` and Study 2 `PRJNA1378553`), `Ctnnb1:2577:C>T` (`27/82`), `Smad4:3221:G>A` (`4/13`), `Axin2:3703:G>A`, and `Eef1a1:1242:G>A` (`14/14` runs).
   - **Shared `Rpa1` RNA Editing:** `Rpa1:2350:A>G` (`14/15` in pooled Fourth, `7/12` in pooled B) and `Rpa1:2787:A>G` (`4/13` Fourth, `3/5` B) were directly observed across unrelated groups, confirming #290's single cross-group shared call as 3'-UTR A-to-I editing.
2. **CMT-93 Control (`ERR18000544` / `PRJEB127440`):** Appeared in NCBI `"MC38"` metadata hits (`CMT93 Cl13`), scored `0.0272` on intestinal markers (`Epcam=0.123, Gpa33=0.023`), and was cleanly rejected (`Unassigned`) by `mc38-check` (and note its single-strand `61 C>A : 0 G>T` excess in 100k reads suggests 8-oxoG / strand-specific library artifact).
3. **Outlier `PRJNA1534888` (`SRR40841911`, `"MC38-MOCK.bam"`):** Expressed epithelial `Epcam` (`238` hits) and `Gpa33` (`152` hits) with `0` hits on A/B/Fourth markers and dozens of homozygous synonymous SNPs (`Rplp0`, `Rps18`, `Hsp90ab1`), matching #290's observation that ~15–16% of MC38-labeled studies fall outside A/B/C/Fourth.

---

## 5. Pilot Limitations

1. **Small clonal SNV counts & Tumor B spectrum caveat:** After normal Blood subtraction (`SRR36390768`) and restricting to clonal group-private variants (`>= 2` independent runs per group), counts are small (`n=5` Tumor A, `n=7` Tumor B, `n=16` Fourth Tumor) with wide 95% Wilson CIs. In particular, Tumor B's clonal point estimate (`42.9% C>T [15.8–75.0%]`, `14.3% C>A [2.6–51.3%]`) differs from #290's reported `46–57% C>A`, **but the CI overlaps #290's range** — this reflects shallow slice depth (`100k` reads across `148` mRNAs) and small `n=7`, **not** a refutation of #290's spectrum claim.
2. ***In vitro* vs. *in vivo* mesenchymal interpretation:** Pure *in vitro* culture confirms **`Vim` is tumor-intrinsic** (`1.000` in A, `1.091` in B, with `Epcam=Gpa33=Axin2=0.000`) while **`Col1a1`, `Col1a2`, `Dcn`, and `Thy1` are strongly inflated by *in vivo* host stroma** (e.g., Tumor B `Col1a1`: `0.151` *in vivo* vs. `0.012` *in vitro*). Thus `Vim` loss of epithelial state is robust, whereas collagen/CAF markers should not be interpreted as sarcoma identity from bulk *in vivo* RNA-seq. `SRR39242170` (TAMs) is now automatically excluded at the manifest stage via `experiment_title`.
3. **Tumor C (`MC38-FABF` / `KRAS G13R`) blind spot:** Raw `MC38-FABF` tumor FASTQs are not deposited in SRA/ENA (`PRJNA681865`/`GSE162432` contains BMDC scRNA-seq only), and `0/25` unseen 2024–2026 BioProjects carried `Kras_G13R` (consistent with #290's reported `4/126 = 3.2%` rarity, expecting `~0.8` hits in 25 studies). Low transcript depth at `Apc`, `Ptpn11`, and `Kras` in `60k–150k`-read slices also limits single-sample sensitivity for those specific driver loci.
4. **Additional SRA metadata hygiene candidates flagged (not silently dropped):** Post-merge scanning of `pilot_eligible_manifest.csv` and `pilot_sra_xml_full.json` flagged: `DRR992153` (`PRJDB41097`, in pilot as `Unassigned`, `experiment_title="ac4C-seq MC38 Ctrl-con"` — epitranscriptomic IP library rather than standard bulk RNA-seq); sibling replicates `SRR39242171` (`TAM_BCG_Rep1`) and `SRR39242168` (`TAM_BCG_Rep3`) of excluded `SRR39242170` (not in pilot); and non-pilot studies `PRJNA1513204` (`SRR40199907–909`, macrophages), `PRJNA1420777` (`SRR37173636–638`, monocytes and tumor), `PRJNA1458599` (`SRR38296949–951`, CAFs), and `PRJNA1428261` (`SRR37365049–051`, `MATEX` CD45neg/CD64DTR).
5. **Germline/editing dilution in unsubtracted pools:** Without paired normal tissue for every A/B cell bank, unsubtracted single-run RNA-seq pools contain `29–40%` `T>C` (`A>G`) editing and strain SNPs.

---

## 6. Figures, Repository & Reproduction Commands

- Repository: `https://github.com/Rahul-Gonal/mc38-check`

- [Fig 1: Mutational Spectra (C>A vs C>T with 95% Wilson CIs)](figures/fig1_mutational_spectra.png) ([SVG](figures/fig1_mutational_spectra.svg))
- [Fig 2: Unbiased 17-Gene Intestinal vs. Mesenchymal Expression Heatmap](figures/fig2_intestinal_vs_mesenchymal_heatmap.png) ([SVG](figures/fig2_intestinal_vs_mesenchymal_heatmap.svg))
- [Fig 3: Classification Distribution Across 25 Unseen 2024–2026 BioProjects](figures/fig3_cohort_distribution.png) ([SVG](figures/fig3_cohort_distribution.svg))

```bash
# Re-run full unit & synthetic CLI test suite
../.venv/bin/python -m unittest discover -s tests -v

# Classify any local FASTQ(.gz) or bounded SRA slice (default --max-reads 1000000)
./mc38-check SRR13594944 --max-reads 100000

# Reproduce Phase 2 audit & Phase 3 figures from cached slices (data/slices/ is gitignored)
../.venv/bin/python src/filter_manifest.py
../.venv/bin/python src/run_pilot_pileup.py
../.venv/bin/python src/audit_pilot_cohort.py
../.venv/bin/python src/make_figures.py
```
