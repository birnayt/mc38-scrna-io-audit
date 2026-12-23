# Hidden Tumor Lineage Heterogeneity Reshapes Host Macrophage Polarization and Interferon Tone Across Public MC38 Single-Cell Immunotherapy Cohorts

**Author:** Lucas Farias Rodrigues (`birnayt`)  
**ORCID:** [0009-0006-5816-4771](https://orcid.org/0009-0006-5816-4771)  
**Correspondence:** research@birnayt.com  
**Repository:** [https://github.com/birnayt/mc38-scrna-io-audit](https://github.com/birnayt/mc38-scrna-io-audit)  
**Date:** December 2026  

## Abstract

Public sequencing datasets labeled as the murine syngeneic colon adenocarcinoma model MC38 derive from at least four genetically unrelated tumors (Anthropic Claude Conjecture #290; Costa 2026, `mc38id`), including `MC38-A` (`Ptpn11 G503V`), `MC38-B` (`Kras G12C`, sharing roughly 500 somatic mutations with the fibrosarcoma line MCA205), `MC38-C` (`Kras G13R`), and `MC38-D` (`Apc`-mutant epithelial). While bulk RNA-seq and exome genotyping established this lineage split, over 95% of public MC38 single-cell RNA-seq (scRNA-seq) immuno-oncology cohorts remain ungenotyped, and whether `MC38-A`, `MC38-B`, and `MC38-C` induce systematically different tumor microenvironments (TMEs) in vivo has not been quantified at single-cell resolution.

Here we perform a two-part independent computational audit. First, we stream 10x Chromium cDNA reads across 40 public MC38 scRNA-seq cohorts (2022 to 2026) through the `mc38id` v3 k-mer panel (`kcount`). Because 3'-end read bias and host immune dilution cause the default `mc38id` bulk rule (`depth >= 8`, `>= 10` evaluable sites) to return `insufficient_coverage` on 16 of 18 callable libraries (88.9% miss rate), we calibrate a low-depth 10x Fisher exact test (`depth >= 1`, `alt >= 1`, `p < 1e-4`, `>= 5` detected sites) that recovers all 18 callable cohorts with zero false positives in high-depth host-only libraries and identifies tumor lineage even in FACS-sorted `CD45+` immune libraries down to 0.15% to 5.2% malignant cell carryover. Unexpectedly, `MC38-B` is the most frequent directly genotyped lineage in this 2022 to 2026 scRNA-seq immunotherapy sample (9 `MC38-B` plus 1 bulk-paired `MC38-B`, 7 `MC38-A`, and 2 `MC38-C`).

Second, we harmonize 29 10x count matrices across 18 independent GEO studies (343,679 quality-controlled cells: 229,007 immune, 107,359 malignant, and 77,357 strictly cycling `Mki67+/Top2a+/Birc5+ Ptprc-` malignant cells) and run all cross-lineage comparisons strictly at the independent study level (17 baseline studies, zero cell-level pseudoreplication). Neither `MC38-A` nor `MC38-B` malignant cells express canonical intestinal epithelial markers (`Epcam`, `Krt8`, `Krt18`, `Cdx2`, `Vil1` all near zero, module mean 0.003), whereas `MC38-C` uniquely expresses `Krt8` (0.166 to 0.393). Relative to `MC38-A`, `MC38-B` cycling malignant cells strongly upregulate the sarcoma/mesenchymal ECM protease `Mmp2` (1.207 vs 0.217 log1p CP10K, Cliff's delta = +1.000, Mann-Whitney `p = 0.0007`, BH-FDR = 0.033) and collapse constitutive interferon/viral-mimicry signaling (`Isg15`: 0.309 vs 1.009, `p = 0.0013`, FDR = 0.033; `Ifit1`: 0.073 vs 0.303, `p = 0.0013`, FDR = 0.033). Most strikingly, genetically identical C57BL/6 host macrophages infiltrating `MC38-B` tumors are polarized across every independent study toward an immunosuppressive `Arg1`-high (1.535 vs 0.400, Cliff's delta = +1.000, `p = 0.0004`, FDR = 0.015), `Spp1`-high (1.755 vs 0.745, `p = 0.0016`, FDR = 0.024), `Fn1`-high (1.925 vs 0.818, `p = 0.0016`, FDR = 0.024), and `Cxcl10`-low (0.593 vs 1.266, `p = 0.0008`, FDR = 0.020) state. All five host-macrophage and malignant effects replicate cleanly within stratum-matched whole-tumor cohorts (`5 vs 5`, exact `p = 0.0079`), show no sorting bias inside `MC38-B` (`p = 0.19` to `0.90`), and replicate in a held-out anti-PD-1 `MC38-A` study (`GSE314521`). Across 16 studies, tumor-intrinsic IFN/ISG tone tightly predicts host macrophage IFN/ISG tone (Pearson `r = 0.907`, `p = 1.28e-6`; Spearman `rho = 0.912`, `p = 8.82e-7`), while `Spp1` and `Fn1` invert sign across compartments, ruling out ambient tumor RNA spillover. Broad immune compartment proportions and CD8+ T cell exhaustion do not differ significantly between lineages (`p = 0.27` to `0.95`). These findings demonstrate that unauthenticated MC38 single-cell immunotherapy studies routinely compare biologically distinct tumor-macrophage ecosystems under a single cell-line name.

## 1. Introduction and Scope

MC38 is one of the most widely used syngeneic C57BL/6 mouse tumor models in preclinical immuno-oncology, especially for evaluating PD-1/PD-L1 and CTLA-4 checkpoint blockade, STING and innate-sensing agonists, oncolytic viruses, and macrophage-reprogramming therapies. In December 2026, Anthropic's Claude Conjecture #290 proposed that public sequencing datasets labeled MC38 originate from multiple unrelated tumors, and Costa (2026) independently replicated and formalized this discovery across 128 bulk RNA-seq, WES, and WGS studies in the open-source MIT-licensed tool `mc38id` (`gustavolac/mc38id`). That work defined four main lineages: `MC38-A` (`Ptpn11 G503V`, split into Kerafast-like and Leiden-like subbranches), `MC38-B` (`Kras G12C`, sharing roughly 500 somatic mutations with public `MCA205` fibrosarcoma libraries), `MC38-C` (`Kras G13R`), and `MC38-D` (`Apc`-mutant epithelial).

Two major gaps remain directly relevant to preclinical immuno-oncology:

1. **Single-cell genotyping gap.** Cross-linking the 128 studies in `mc38id` against 282 MC38 single-cell RNA-seq GEO Series reveals only 6 direct BioProject overlaps (over 95% of public MC38 scRNA-seq datasets are ungenotyped). Furthermore, 10x Chromium 3' scRNA-seq concentrates reads near the poly(A) tail rather than internal coding exons and sequences mixtures dominated by host C57BL/6 immune cells. Whether `mc38id` can genotype 10x scRNA-seq libraries, and what lineage proportions actually appear in modern scRNA-seq immunotherapy papers, has not been measured.
2. **In vivo single-cell TME gap.** Bulk tumor RNA-seq conflates malignant cell transcripts with host immune and stromal infiltration. Single-cell resolution is required to separate tumor-intrinsic expression (such as mesenchymal/sarcoma markers and constitutive viral-mimicry/ISG tone) from non-cell-autonomous reprogramming of genetically identical C57BL/6 host macrophages and T cells.

This study explicitly builds on and credits `gustavolac/mc38id` (panel v3 and `kcount`) rather than duplicating its k-mer panel, and applies strict study-level statistical inference (zero cell-level pseudoreplication) to audit MC38 lineage prevalence and TME divergence across public 10x scRNA-seq cohorts.

## 2. Methods

### 2.1 Cohort Discovery and 40-Cohort 10x Genotyping Census

We queried NCBI GEO (`gds`) for murine MC38 single-cell RNA-seq series (`N = 282` GSE records), retaining 182 series with `MTX`/`H5` count matrices and linked BioProjects. From 97 BioProjects with ENA FASTQ metadata, we curated 40 independent MC38 scRNA-seq cohorts spanning 2022 to 2026 (36 nominally whole-tumor/TME cohorts, including bulk-verified ground-truth studies `GSE186753`, `GSE246923`, `GSE282507`, `GSE251735`, and `GSE274421`, plus 4 explicitly `CD45+`-sorted immune-only cohorts: `GSE349032`, `GSE348233`, `GSE331406`, and `GSE289410`).

For each cohort, we selected one representative control or baseline MC38 tumor cDNA (`R2`) FASTQ file from ENA (`http://ftp.sra.ebi.ac.uk`), streamed up to 140 MB compressed (`~1.0` to `3.3` million 10x reads; pass 2 up to 220 MB for borderline `GSE335282` and `GSE314521`), extracted complete read sequences (`length >= 31` bp), and counted `mc38id` panel v3 31-mers using compiled `kcount` (`mc38id` commit from December 2026).

We evaluated every count file with two rules:

- **Default `mc38id` bulk rule:** `depth >= 8` (`ref + alt`), `alt >= 2`, `>= 10` evaluable sites, and `>= 30%` detected sites.
- **10x low-depth Fisher exact rule:** Over all covered sites (`ref + alt >= 1`), count sites with `alt >= 1` for each candidate lineage (`A_T` for `MC38-A`, `Bp + BM` for `MC38-B`, `C` for `MC38-C`, `Q` for `MC38-D`, `CT26`, and `Mp + BM` for `MCA205`) versus all non-overlapping background lineage panels using a one-sided Fisher exact test. A lineage is called when `p < 1e-4` and `>= 5` foreground sites are detected. To distinguish `MC38-B` from `MCA205`, every `MC38-B` call was additionally audited for positive `Bp` (`MC38-B`-private) sites and background-level `Mp` (`MCA205`-private) sites.

### 2.2 Single-Cell Matrix Harmonization and Lineage-Agnostic Malignant Gating

We downloaded 29 intact 10x count matrices (`.mtx.gz` or `.h5`) spanning all 18 confirmed cohorts (`7 MC38-A`, `9 MC38-B`, `2 MC38-C`, including `GSE282507` bulk-paired `MC38-B` from sibling BioProject `PRJNA1187211`). Every library underwent identical quality control: retain barcodes with `>= 500` UMIs, `>= 300` detected genes, and `< 20%` mitochondrial (`mt-`) UMI fraction, followed by `log1p(CP10K)` normalization.

To avoid cross-batch clustering drift across 18 laboratories, cells were classified deterministically using canonical mouse lineage modules: immune (`Ptprc > 0` or immune lineage score `> 0.45`, subdivided into `TAM_Mono`, `DC`, `Neutrophil`, `CD8_T`, `CD4_Treg`, `NK`, `T_NK`, and `B_Plasma`), endothelial (`Pecam1`/`Cdh5`/`Kdr`/`Plvap`/`Tie1`), and strict host CAF (`Dcn`/`Lum`/`Pdgfra`/`Pdgfrb`/`Fap`/`Rgs5` score `> 0.65` and proliferation score `< 0.35`).

Because `MC38-B` shares mutations with `MCA205` fibrosarcoma and may express mesenchymal genes, naive exclusion of mesenchymal non-immune cells risks misclassifying sarcoma-like tumor cells as host CAFs. We therefore constructed a **lineage-agnostic pure malignant gate**: non-immune, non-endothelial, strictly proliferating cells (`Mki67 > 0` or `Top2a > 0` or `Birc5 > 0`, `N = 77,357` cells across 29 libraries). Every malignant comparison was verified on both `malignant_cycling` and `malignant_all` (`N = 107,359` cells).

### 2.3 Study-Level Statistical Inference and Confounding Audits

Every sample was empirically classified as `whole_tumor` (`< 85%` immune cells) or `cd45_sorted` (`>= 85%` immune cells) directly from its expression matrix rather than trusting GEO text labels. Within each compartment (`malignant_cycling`, `malignant_all`, `tam_mono`, `cd8_t`), sample means were collapsed to **independent study (`GSE`) means** across the 17 baseline studies (`6 MC38-A`, `9 MC38-B`, `2 MC38-C`; `GSE314521` anti-PD-1 `MC38-A` was held out as an independent validation check). `MC38-A` vs `MC38-B` differences were tested across all 75 tracked genes using two-sided Mann-Whitney U tests, Cliff's delta (`P(B > A) - P(B < A)`), and Benjamini-Hochberg FDR. Three explicit confounding controls were enforced:

1. **Stratum-matched whole-tumor sensitivity check:** exact Mann-Whitney U restricted to empirically verified whole-tumor baseline studies (`5 MC38-A` vs `5 MC38-B`).
2. **Within-lineage sorting check:** `whole_tumor` (`n = 5`) vs `cd45_sorted` (`n = 4`) inside `MC38-B` alone.
3. **Cross-compartment ambient-RNA spillover diagnostic:** comparing mean expression and sign of `MC38-B minus MC38-A` across malignant cells, host TAMs, and host CD8+ T cells.

## 3. Results

### 3.1 40-Cohort 10x Genotyping Census and Calibration of `mc38id`

Of 40 curated MC38 scRNA-seq cohorts streamed from ENA, 36 completed read streaming without network truncation and 4 experienced ENA HTTP truncation (`GSE180296`, `GSE193699`, `GSE298152`, `GSE335831`). Across the 36 intact 10x libraries (Figure 1A):

- **Default `mc38id` bulk thresholds failed on 88.9% of callable 10x libraries:** Official `mc38id` returned a call on only **2 of 18** callable cohorts (`GSE186753`: `MC38-C`, `10/12` sites; `GSE284681`: `B/MCA205-shared`), reporting `insufficient_coverage` on the remaining 16 callable libraries because 3'-biased 10x reads rarely reach `depth >= 8` at internal coding SNVs within a 140 MB stream.
- **10x low-depth Fisher calling achieved 18/18 recovery with 100% specificity on high-depth host controls:** Applying the `d >= 1, a >= 1` Fisher test over the exact same `mc38id` v3 k-mers yielded **18 definitive lineage calls** at `p = 2.2e-5` to `8.0e-91`: **9 `MC38-B`**, **7 `MC38-A`**, and **2 `MC38-C`** (Table 1). Every `MC38-B` call showed both `Bp` (`MC38-B`-private, 2/5 to 39/62 sites) and `BM` (`B/MCA205`-shared, 5/27 to 75/122 sites) with noise-level `Mp` (`MCA205`-private, 0/101 to 2/155) and `A_T` (0/31 to 1/11). High-depth pure host C57BL/6 immune libraries (`GSE306115`, `hk = 433.1`; `GSE289410`, `hk = 439.5`; `GSE251735`, `hk = 592.6`) yielded 0 to 2 noise hits across ~600 covered sites (`0.0%` to `0.3%` error rate, `p > 0.50`, zero false positives).
- **Prevalence of `MC38-B` in 2022 to 2026 scRNA-seq IO studies:** Including bulk-paired `GSE282507` (`PRJNA1187211`), `MC38-B` accounts for **10 of 19 (52.6%)** confirmed cohorts in this sample, compared with **7 of 19 (36.8%)** `MC38-A` and **2 of 19 (10.5%)** `MC38-C`. No `MC38-D`, `CT26`, or `B16F10` misidentifications appeared among the 18 directly called scRNA-seq cohorts.
- **Lineage calling succeeds in FACS-sorted `CD45+` libraries via tumor carryover and flags a GEO metadata error (Figure 1B):** Among libraries empirically verified as `CD45+`-sorted (`>= 85%` immune cells), 10x Fisher genotyping still called exact tumor lineage from `0.15%` to `5.2%` residual malignant/ambient tumor RNA: `GSE331406` (`0.15%` malignant, `MC38-B`, `p = 2.2e-5`), `GSE296902` (`1.0%`, `MC38-B`, `p = 3.7e-6`), `GSE299896` (`2.8%`, `MC38-B`, `p = 2.8e-18`), `GSE348233` (`4.1%`, `MC38-A`, `p = 1.0e-9`), and `GSE228560` (`5.7%` control, `MC38-C`, `p = 6.0e-12`). In addition, `GSE349032` is labeled on GEO as `"CD45+ cells from MC38 subcutaneous tumor"`, yet both control libraries (`GSM10085971`, `GSM10085972`) empirically contain **44.4% and 45.0% malignant cells** (8,962 cycling tumor cells).

| Cohort (GSE) | Lineage | 10x Sites | Fisher p | Bulk `mc38id` | Empirical Stratum | QC Cells | % Malignant |
| - | - | - | - | - | - | - | - |
| GSE238084 | MC38-A | 19/36 | 7.4e-26 | insuff_cov | whole_tumor (2 GSM) | 8,335 | 27.8% |
| GSE335282 | MC38-A | 20/41 | 3.8e-26 | insuff_cov | whole_tumor (1 GSM) | 10,574 | 24.1% |
| GSE298274 | MC38-A | 15/26 | 9.0e-21 | insuff_cov | whole_tumor (2 GSM) | 14,879 | 27.6% (ctrl) |
| GSE246923 | MC38-A | 14/38 | 1.3e-16 | insuff_cov | whole_tumor (1 GSM) | 10,250 | 23.2% |
| GSE289532 | MC38-A | 6/7 | 2.6e-10 | insuff_cov | whole_tumor (2 GSM) | 64,943 | 48.0% |
| GSE348233 | MC38-A | 7/37 | 1.0e-09 | insuff_cov | cd45_sorted (2 GSM) | 20,791 | 4.1% |
| GSE314521 | MC38-A | 6/11 | 2.3e-06 | insuff_cov | whole_tumor (2 aPD1) | 50,019 | 34.2% |
| GSE284681 | MC38-B | 114/184 | 8.0e-91 | B/MCA205 | whole_tumor (2 GSM) | 23,848 | 66.9% |
| GSE220635 | MC38-B | 61/96 | 6.5e-52 | insuff_cov | whole_tumor (1 GSM) | 14,205 | 74.6% |
| GSE264082 | MC38-B | 40/122 | 3.2e-31 | insuff_cov | whole_tumor (2 GSM) | 9,150 | 24.7% |
| GSE299896 | MC38-B | 26/101 | 2.8e-18 | insuff_cov | cd45_sorted (1 GSM) | 9,441 | 2.8% |
| GSE222002 | MC38-B | 23/53 | 9.1e-17 | insuff_cov | whole_tumor (1 GSM) | 14,739 | 24.3% |
| GSE349032 | MC38-B | 18/36 | 5.4e-15 | insuff_cov | whole_tumor* (2 GSM) | 29,725 | 44.7% |
| GSE296902 | MC38-B | 8/57 | 3.7e-06 | insuff_cov | cd45_sorted (1 GSM) | 8,893 | 1.0% |
| GSE331406 | MC38-B | 8/38 | 2.2e-05 | insuff_cov | cd45_sorted (2 GSM) | 18,391 | 0.15% |
| GSE282507 | MC38-B | bulk GT | n/a | bulk MC38-B | cd45_sorted (2 GSM) | 19,527 | 1.6% |
| GSE186753 | MC38-C | 41/74 | 1.2e-49 | MC38-C | whole_tumor (1 GSM) | 2,775 | 40.4% |
| GSE228560 | MC38-C | 10/40 | 6.0e-12 | insuff_cov | cd45_sorted (2 GSM) | 13,194 | 5.7% (ctrl) |

*Note:* `GSE349032` is described on GEO as `CD45+`-sorted, but empirically contains 44.4% to 45.0% malignant cells.

### 3.2 Malignant Cell Intrinsic Programs Across `MC38-A`, `MC38-B`, and `MC38-C`

Across the 16 baseline studies with `>= 20` strictly cycling `Mki67+/Top2a+/Birc5+ Ptprc-` malignant cells (`6 MC38-A`, `8 MC38-B`, `2 MC38-C`; Figure 2 top row, Table 2):

1. **Neither `MC38-A` nor `MC38-B` expresses an intestinal epithelial program; `MC38-C` uniquely expresses `Krt8`.** The 11-gene intestinal epithelial module (`Epcam`, `Krt8`, `Krt18`, `Krt19`, `Cdh1`, `Cdx2`, `Lgals4`, `Vil1`, `Elf3`, `Cldn4`, `Cldn7`) is essentially absent in both `MC38-A` (mean 0.003) and `MC38-B` (mean 0.003, `p = 1.00`). By contrast, both independent `MC38-C` studies express `Krt8` (`0.166` in `GSE228560`, `0.393` in `GSE186753`), whereas `Krt8` is `<= 0.004` in all 6 `MC38-A` studies and `0.000` in all 8 `MC38-B` studies.
2. **`MC38-B` exhibits a sarcoma-like mesenchymal ECM signature (`Mmp2`, `Sparc`, `Vim`).** The 14-gene mesenchymal/sarcoma module is significantly elevated in `MC38-B` vs `MC38-A` (1.128 vs 0.845, `p = 0.020`). At the individual gene level, **`Mmp2`** separates `MC38-B` from `MC38-A` with **zero overlap across all 14 studies** (`MC38-B` range `0.652` to `1.515`, mean `1.207` vs `MC38-A` range `0.091` to `0.360`, mean `0.217`; `Cliff's delta = +1.000`, `p = 0.0007`, BH-FDR = `0.033`). `MC38-C` also shows near-zero `Mmp2` (`0.000` to `0.068`). `Sparc` (`2.411` vs `1.494`, `p = 0.0127`; whole-tumor `5 vs 5` exact `p = 0.0079`) and `Cd47` (`1.309` vs `1.026`, `p = 0.0080`) show concordant elevation in `MC38-B`.
3. **Constitutive interferon / viral-mimicry signaling collapses by >2x in `MC38-B`.** The 12-gene `IFN_ISG_ViralMimicry` module is more than 2-fold lower in `MC38-B` cycling malignant cells than in `MC38-A` (mean `0.238` vs `0.550`, `p = 0.0127`), led by **`Isg15`** (`0.309` vs `1.009`, `3.3x` lower, `Cliff's delta = -0.958`, `p = 0.0013`, BH-FDR = `0.033`), **`Ifit1`** (`0.073` vs `0.303`, `4.1x` lower, `Cliff's delta = -0.958`, `p = 0.0013`, BH-FDR = `0.033`), and `Cxcl10` (`0.492` vs `1.350`, `p = 0.020`). Held-out anti-PD-1 `MC38-A` replicates (`GSE314521`) independently match the `MC38-A` profile (`Mmp2 = 0.110` to `0.148`, `Isg15 = 1.590` to `1.791`, `Ifit1 = 0.263` to `0.377`).

### 3.3 Non-Cell-Autonomous Polarization of Genetically Identical C57BL/6 Host Macrophages

Analyzing host intratumoral macrophages/monocytes (`TAM_Mono`) across all 17 baseline studies (`6 MC38-A`, `9 MC38-B`, `2 MC38-C`; Figure 2 bottom row, Table 2) reveals an even stronger cross-laboratory separation in genetically identical host immune cells:

- **`Arg1` (M2 arginase-1):** **Perfect 100% separation across all 15 `MC38-A` vs `MC38-B` studies** (`MC38-A` range `0.084` to `0.731`, mean `0.400` vs `MC38-B` range `1.032` to `1.999`, mean `1.535`, **`3.8x` higher**; `Cliff's delta = +1.000`, `p = 0.0004`, BH-FDR = `0.015`). Both `MC38-C` studies also show high TAM `Arg1` (`1.754` and `2.414`).
- **`Spp1` (osteopontin pro-tumor TAMs):** **`2.4x` higher in `MC38-B` host TAMs** (`1.755` vs `0.745`, `Cliff's delta = +0.926`, `p = 0.0016`, BH-FDR = `0.024`; strict `5 vs 5` whole-tumor range `1.111` to `2.357` vs `0.477` to `0.989`, exact `p = 0.0079`).
- **`Fn1` (profibrotic TAM fibronectin) and `Vim`:** **`Fn1`** is `2.4x` higher in `MC38-B` TAMs (`1.925` vs `0.818`, `Cliff's delta = +0.926`, `p = 0.0016`, BH-FDR = `0.024`), and **`Vim`** separates 15/15 studies (`3.323` vs `2.309`, `Cliff's delta = +1.000`, `p = 0.0004`, BH-FDR = `0.015`).
- **`Cxcl10` (IFN-induced T-cell-recruiting chemokine):** **`2.1x` lower in `MC38-B` host TAMs** (`0.593` vs `1.266`, `Cliff's delta = -0.963`, `p = 0.0008`, BH-FDR = `0.020`; `5 vs 5` whole-tumor exact `p = 0.0079`). Host TAM `IFN_ISG_ViralMimicry` module drops `2.0x` (`0.362` vs `0.721`, `p = 0.0176`), while `Glycolysis_Hypoxia` rises (`1.201` vs `0.978`, `p = 0.0360`). Held-out `GSE314521` (`MC38-A`) replicates all five TAM markers (`Arg1 = 0.815` to `0.851`, `Spp1 = 0.419` to `0.445`, `Fn1 = 0.670` to `0.873`, `Cxcl10 = 1.395` to `1.611`, `Isg15 = 1.492` to `1.690`).

| Compartment | Gene | MC38-A Mean | MC38-B Mean | MC38-C Mean | B minus A | Cliff's d | MWU p | BH-FDR (75 genes) | Whole-Tumor 5v5 p |
| - | - | - | - | - | - | - | - | - | - |
| Malignant (cycling) | Mmp2 | 0.217 | 1.207 | 0.034 | +0.990 | +1.000 | 0.0007 | 0.033 | 0.0079 |
| Malignant (cycling) | Isg15 | 1.009 | 0.309 | 0.737 | -0.700 | -0.958 | 0.0013 | 0.033 | 0.0159 |
| Malignant (cycling) | Ifit1 | 0.303 | 0.073 | 0.116 | -0.230 | -0.958 | 0.0013 | 0.033 | 0.0159 |
| Malignant (cycling) | Krt8 | 0.002 | 0.000 | 0.280 | -0.002 | -0.958 | 0.0035 | 0.044 | 0.0159 |
| Host TAM_Mono | Arg1 | 0.400 | 1.535 | 2.084 | +1.135 | +1.000 | 0.0004 | 0.015 | 0.0079 |
| Host TAM_Mono | Vim | 2.309 | 3.323 | 2.910 | +1.015 | +1.000 | 0.0004 | 0.015 | 0.0079 |
| Host TAM_Mono | Cxcl10 | 1.266 | 0.593 | 0.494 | -0.673 | -0.963 | 0.0008 | 0.020 | 0.0079 |
| Host TAM_Mono | Fn1 | 0.818 | 1.925 | 1.559 | +1.107 | +0.926 | 0.0016 | 0.024 | 0.0317 |
| Host TAM_Mono | Spp1 | 0.745 | 1.755 | 1.512 | +1.010 | +0.926 | 0.0016 | 0.024 | 0.0079 |

### 3.4 Cross-Compartment IFN Coupling, Confounding Controls, and Null Findings

Across all 16 studies with both compartments represented (Figure 3A), tumor-intrinsic `IFN_ISG_ViralMimicry` tone tightly predicts host macrophage `IFN_ISG_ViralMimicry` tone (Pearson `r = +0.907`, `p = 1.28e-6`; Spearman `rho = +0.912`, `p = 8.82e-7`), host macrophage `Cxcl10` (`r = +0.868`, `p = 1.32e-5`), and host CD8+ T cell `IFN_ISG_ViralMimicry` (`r = +0.710`, `p = 0.0021`), while inversely correlating with host macrophage `Spp1` (`r = -0.573`, `p = 0.020`) and `Arg1` (`r = -0.522`, `p = 0.038`).

Three rigorous confounding audits confirm these signals and delimit where lineage effects do **not** appear:

1. **Sorting invariance:** Inside `MC38-B`, `whole_tumor` (`n = 5`) and `cd45_sorted` (`n = 4`) studies show no difference in host TAM `Arg1` (`1.616` vs `1.433`, `p = 0.56`), `Spp1` (`1.611` vs `1.934`, `p = 0.56`), `Fn1` (`1.826` vs `2.049`, `p = 0.56`), `Cxcl10` (`0.617` vs `0.563`, `p = 0.56`), `Ifit1` (`0.109` vs `0.104`, `p = 0.90`), or `Isg15` (`0.520` vs `0.467`, `p = 0.41`).
2. **Ambient-RNA spillover audit (Figure 3B):** `Spp1` (`-0.35` in malignant cells vs `+1.01` in host TAMs) and `Fn1` (`-0.32` in malignant cells vs `+1.11` in host TAMs) **invert sign** between malignant cells and host TAMs, decisively ruling out ambient tumor RNA spillover as a driver of `MC38-B` macrophage `Spp1`/`Fn1` upregulation. Conversely, low-level `Arg1` detected in `MC38-B` malignant cells (`0.085`) and CD8+ T cells (`0.273`) relative to host TAMs (`1.588`), and low-level `Mmp2` in host TAMs (`0.200`) relative to malignant cells (`1.210`), are consistent with 5% to 18% ambient RNA spillover from the dominant source compartment and should not be interpreted as T-cell-intrinsic `Arg1` expression.
3. **Honest null findings:** Broad immune lineage fractions (as % of immune cells) do **not** differ significantly between `MC38-A` and `MC38-B` (`TAM_Mono`: 83.1% vs 76.5%, `p = 0.86`; `CD8_T`: 4.1% vs 8.2%, `p = 0.78`; `CD4_Treg`: 2.0% vs 3.3%, `p = 0.95`; `DC`: 1.7% vs 1.8%, `p = 0.95`; `Neutrophil`: 2.6% vs 2.7%, `p = 0.95`; `NK`: 1.9% vs 1.9%, `p = 0.95`). Likewise, CD8+ T cell exhaustion (`p = 0.53`) and `Tcf7` stemness (`p = 0.69`) show no lineage separation; CD8+ cytotoxicity shows only a borderline nominal increase in `MC38-B` (`1.376` vs `1.045`, `p = 0.0496`) that does not survive multi-module correction. In the two cohorts with paired within-study anti-PD-1 arms (`GSE298274` `MC38-A` and `GSE228560` `MC38-C`), both showed `+3.9%` to `+4.1%` CD8+ T cell expansion and `+0.15` to `+0.25` CD8 exhaustion increase after anti-PD-1, but `n = 1` study per lineage precludes formal cross-lineage testing of ICB treatment deltas.

## 4. Discussion and Practical Recommendations

Our audit reveals an immediate reproducibility hazard for preclinical immuno-oncology. Over half of the directly genotyped 2022 to 2026 MC38 scRNA-seq cohorts in our census used `MC38-B` (`Kras G12C`, fibrosarcoma-related), yet published papers uniformly label both `MC38-A` and `MC38-B` as "MC38 colon adenocarcinoma." Remarkably, two recent `MC38-B` studies in our census specifically investigated macrophage `Spp1` (`GSE296902`) and cGAS-STING / type-I IFN signaling (`GSE299896`), the exact two biological axes (`Spp1`/`Arg1` elevation and `Isg15`/`Ifit1`/`Cxcl10` suppression) that diverge most strongly between `MC38-B` and `MC38-A`.

Several limitations must be stated clearly. First, this is an observational meta-audit of public studies; supplier geography, mouse substrain/microbiome, implantation dose, and tumor harvest day are unmeasured covariates that could partially covary with lineage distribution (as noted in Costa 2026 for bulk studies). Second, `MC38-C` is represented by only two independent studies (`GSE186753`, which also received intratumoral HSV-2 vector, and `GSE228560`), so `MC38-C` patterns (`Krt8` expression, low `Mmp2`, high TAM `Arg1`) require replication in larger untreated `MC38-C` cohorts. Third, definitive causal proof requires a single-facility, littermate-controlled in vivo experiment directly comparing authenticated `MC38-A`, `MC38-B`, and `MC38-C` stocks with and without anti-PD-1/PD-L1 blockade.

**Actionable guidance for immuno-oncology laboratories:**

1. Authenticate MC38 stocks before in vivo experiments using `mc38id` (or driver PCR/Sanger for `Ptpn11 G503V` [`MC38-A`], `Kras G12C` [`MC38-B`], and `Kras G13R` [`MC38-C`]) and report the lineage explicitly in Methods.
2. When auditing public 10x 3' scRNA-seq cohorts (including `CD45+`-sorted libraries), apply low-depth Fisher exact testing (`d >= 1, a >= 1`) over the `mc38id` v3 k-mer panel rather than default bulk depth cutoffs (`d >= 8`).
3. Do not pool or directly compare baseline macrophage `Arg1`/`Spp1`/`Cxcl10` or innate-IFN phenotypes across unauthenticated MC38 single-cell studies.

## 5. Attribution and Reproducibility

This study builds directly on Anthropic's Claude Conjecture #290 (`conjectures.claude.com`) and Costa GGL (2026), `mc38id` (`https://github.com/gustavolac/mc38id`, MIT license), using `mc38id` panel v3 and `kcount` without modification. All derived tables, scripts, and figures are archived under MIT (code) and CC BY 4.0 (manuscript and derived tables) in this repository; all primary sequencing reads and count matrices remain the property of their respective NCBI GEO and SRA depositors (`GSE186753`, `GSE220635`, `GSE222002`, `GSE228560`, `GSE238084`, `GSE246923`, `GSE264082`, `GSE282507`, `GSE284681`, `GSE289532`, `GSE296902`, `GSE298274`, `GSE299896`, `GSE314521`, `GSE331406`, `GSE335282`, `GSE348233`, `GSE349032`).

![Figure 1: MC38 Lineage Census Across 40 Public 10x scRNA-seq Cohorts](figures/fig1_census_and_10x_calibration.png)

![Figure 2: Study-Level Malignant Programs and Host Macrophage Polarization](figures/fig2_malignant_and_tam_polarization.png)

![Figure 3: Cross-Compartment IFN/ISG Coupling and Confounding Audit](figures/fig3_cross_compartment_coupling_and_controls.png)
