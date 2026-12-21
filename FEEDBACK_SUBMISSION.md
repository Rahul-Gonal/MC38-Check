# Feedback Submission — Claude Conjectures #290

**Verdict:** Independent computational support for Limitations 1 and 3, partial/low-n replication for Limitation 2, and concrete SRA metadata caveats for downstream MC38 audits.

**Target:** https://conjectures.claude.com/genome-gazing/290  
**Repo:** https://github.com/Rahul-Gonal/mc38-check  
- **Date:** December 2026 | **Version:** `main` (post-PR #1 audit sync)
- **Reproduce:** `python3 -m unittest discover -s tests -v`; `./mc38-check SRR13594944 --max-reads 100000` (`data/slices/` gitignored)

## Summary (`mc38-check`)

Laptop-scale C++20/Python audit on bounded RNA-Seq slices (`60k–150k` reads/run; **43 pilot runs**, `345.90 MB`, + Blood ctrl `8.23 MB`).

1. **Shared founders (Limitation 1):** Across 148 RefSeq mRNAs, filtered non-paralog sharing (`>=50%`/group) was `0`. Unfiltered sharing (`depth>=2, alt>=2`) gave `9` variants at `>=50%` — all `Tuba1b` paralogs — plus `Rpa1:2350:A>G` editing (`14/15` Fourth, `7/12` B); `0` shared cancer drivers.
2. **Expression & *in vitro* control (Lim. 3):** On a 17-gene RefSeq CDS 27-mer panel (`3,400` probes, no A/B/C exclusion), Fourth (`PRJNA698537` n=9; `PRJNA1378553` n=5, `34 Blood` excl.) was **`~35–46×` higher** in epithelial genes (`0.0365`/`0.0353` HK-norm) than A (`0.0008`, n=6) and B (`0.0010`, n=15). *In vitro* cultures confirm **`Vim` is tumor-intrinsic** (A `1.000`, n=3; B `1.091`, n=6; `Epcam=Gpa33=Axin2=0.000`), while `Col1a1`/`Col1a2`/`Dcn`/`Thy1` are stroma-inflated *in vivo* (B `Col1a1`: `0.151→0.012`, `Dcn`: `0.149→0.024`, `Thy1`: `0.043→0.000`).
3. **Mutational spectra (Limitation 2):** Blood-subtracted (`SRR36390768`) clonal group-private SNVs (`>=2` runs) gave **`60.0% C>A`** (`[23.1–88.2%]`, `3:0` coding `G>T:C>A`) in A (n=5) vs. **`75.0% C>T`** (`[50.5–89.8%]`, `6.3% C>A`) in Fourth (n=16). Unsubtracted pools show `29–40% T>C` editing/strain dilution (CC531 drops to `17.8% C>T`).
4. **Cohort & hygiene:** Held-out Fourth: **`11/11` (100%)**. Across **25 unseen 2024–2026 bulk MC38 BioProjects**: **`15` B (`60.0%`), `6` A (`24.0%`), `4` Unassigned (`16.0%`), `0` C, `0` Fourth**. `SRR39242170` (TAMs) is excluded via `experiment_title` (`"macrophage"`).

## Pilot Limitations

- **Low clonal n / Tumor B:** Small counts (5 A, 7 B, 16 Fourth) yield wide Wilson CIs; Tumor B (`42.9% C>T [15.8–75.0%]`, `14.3% C>A [2.6–51.3%]`) overlaps #290's `46–57% C>A` (slice-depth caveat, not refutation).
- **Tumor C (`MC38-FABF` / `KRAS G13R`):** No raw tumor FASTQs in SRA/ENA (`PRJNA681865`/`GSE162432` has BMDC scRNA-seq only; `GSE130624`/`93369`/`93370` are arrays). `0/25` fits #290's `4/126` (`3.2%`) rarity.
- **SRA noise:** `PRJNA1378553` mixes `34 Blood` with `35 Tumour`; `"MC38"` searches also pull `CMT93` (`ERR18000544`), `CD45+` TILs, TAMs (`SRR39242170`), and `ac4C-seq` (`DRR992153`).

## Audited Accessions

| Role | BP | Runs | Calls / Notes |
|---|---:|---:|---|
| Fourth S1 (`PRJNA698537`) | 1 | 9 | `9/9 Fourth` (train: `SRR13594944`, `SRR13594948` + 7 held-out) |
| Fourth S2 (`PRJNA1378553`) | 1 | 5 (`+1 Blood`) | `5/5 Fourth` (train: `SRR36390740` + 4 held-out; `34 Blood` excl.) |
| **Fourth Total** | **2** | **14** | **`14/14 Fourth` (3 train + 11 held-out)** |
| CC531 Rat (`PRJNA940677`) | 1 | 3 | `SRR23694011–013`; all `Unassigned` |
| CMT-93 (`PRJEB127440`) | 1 | 1 | `ERR18000544`; `Unassigned` |
| 2024–2026 MC38 Cohort | 25 | 25 | `15 B (60.0%)`, `6 A (24.0%)`, `4 Unassigned (16.0%)`, `0 C/Fourth` |

> Full results: [`pilot_classifications.csv`](https://github.com/Rahul-Gonal/mc38-check/blob/main/data/pilot_classifications.csv), [`pilot_audit_results.json`](https://github.com/Rahul-Gonal/mc38-check/blob/main/data/pilot_audit_results.json), [`phase2_audit_report.md`](https://github.com/Rahul-Gonal/mc38-check/blob/main/reports/phase2_audit_report.md).
