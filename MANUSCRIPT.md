# Hidden Tumor Lineage Heterogeneity Associates With Divergent Host Macrophage Polarization and Interferon Tone Across Public MC38 Single-Cell Immunotherapy Cohorts

**Author:** Lucas Farias Rodrigues (`birnayt`)  
**ORCID:** [0009-0006-5816-4771](https://orcid.org/0009-0006-5816-4771)  
**Correspondence:** research@birnayt.com  
**Repository:** [https://github.com/birnayt/mc38-scrna-io-audit](https://github.com/birnayt/mc38-scrna-io-audit)  
**Version:** 1.1.0 (December 2026)  

## Abstract

Public sequencing datasets labeled as the murine syngeneic colon adenocarcinoma model MC38 derive from at least four genetically unrelated tumors (Anthropic Claude Conjecture #290; Costa 2026, `mc38id`), including `MC38-A` (`Ptpn11 G503V`), `MC38-B` (`Kras G12C`, sharing roughly 500 somatic mutations with the fibrosarcoma line MCA205), `MC38-C` (`Kras G13R`), and `MC38-D` (`Apc`-mutant epithelial). While bulk RNA-seq and exome genotyping established this lineage split, over 95% of public MC38 single-cell RNA-seq (scRNA-seq) immuno-oncology cohorts remain ungenotyped, and whether `MC38-A`, `MC38-B`, and `MC38-C` co-occur with systematically different single-cell tumor microenvironments (TMEs) in vivo has not been quantified.

Here we conduct a three-stage independent computational audit with strict out-of-sample validation and zero cell-level pseudoreplication. First, across 40 discovery MC38 scRNA-seq cohorts (2022 to 2026) streamed through the `mc38id` v3 k-mer panel (`kcount`), 3'-end read bias and host immune dilution cause the default `mc38id` bulk rule (`depth >= 8`, `>= 10` evaluable sites) to return `insufficient_coverage` on 16 of 18 callable libraries (88.9% miss rate). A low-depth 10x Fisher exact rule (`depth >= 1`, `alt >= 1`, `p < 1e-4`, `>= 5` sites) over the same k-mer panel recovers 18 of 18 callable discovery cohorts, including FACS-sorted `CD45+` libraries with 0.15% to 5.2% malignant carryover. Second, freezing all parameters with zero recalibration, we evaluate the 10x classifier on 29 independent validation runs: 9 of 9 (100%) biological replicates match the primary call (`3 MC38-A`, `4 MC38-B`, `2 MC38-C`; default bulk rule missed 4 of 9), 6 of 6 (100%) non-MC38 negative controls (`CT26`, `LLC`, `B78`, lymph node, spleen) produce zero false-positive MC38 calls while correctly identifying both `CT26` libraries (including `CD45+`-sorted `CT26` at `p = 1.3e-18`), and 7 of 7 callable completely unseen MC38 cohorts (`4 MC38-A`, `3 MC38-B`) are recovered versus 1 of 7 under bulk thresholds (85.7% bulk miss rate). Across all 26 confirmed MC38 scRNA-seq cohorts (54 screened), `MC38-B` represents 50.0% (13/26), `MC38-A` 42.3% (11/26), and `MC38-C` 7.7% (2/26).

Third, harmonizing 29 discovery matrices (18 studies, 343,679 QC cells) and 8 unseen held-out matrices (6 studies, 66,937 QC cells; combined 37 libraries, 24 independent GEO studies, 410,616 QC cells) strictly at the study level reveals reproducible, non-overlapping cross-laboratory associations. Neither `MC38-A` nor `MC38-B` cycling malignant cells (`Mki67+/Top2a+/Birc5+ Ptprc-`) express intestinal epithelial markers (module mean 0.003 in both), whereas `MC38-C` uniquely expresses `Krt8` (0.166 to 0.393). In discovery baseline studies (`6 MC38-A` vs `8 to 9 MC38-B`), `MC38-B` associates with higher malignant `Mmp2` (1.207 vs 0.217, BH-FDR = 0.033), lower malignant `Isg15` (0.309 vs 1.009, FDR = 0.033) and `Ifit1` (0.073 vs 0.303, FDR = 0.033), and divergent host C57BL/6 macrophage (`TAM_Mono`) profiles: higher `Arg1` (1.535 vs 0.400, FDR = 0.015), `Spp1` (1.755 vs 0.745, FDR = 0.024), `Fn1` (1.925 vs 0.818, FDR = 0.024), and `Vim` (3.323 vs 2.309, FDR = 0.015), alongside lower `Cxcl10` (0.593 vs 1.266, FDR = 0.020). All 9 pre-specified markers and modules replicate in the exact predicted direction in the 6 completely unseen held-out studies (`3 MC38-A` vs `3 MC38-B`), with 7 of 9 achieving zero overlap (`3/3 vs 3/3`, `AUROC = 1.00`, exact Mann-Whitney `p = 0.100`). Across all 21 combined `MC38-A` and `MC38-B` baseline studies, host macrophage `Arg1` (`AUROC = 1.000`, `p = 1.43e-4`), `Vim` (`AUROC = 1.000`, `p = 1.43e-4`), and malignant `Mmp2` (`AUROC = 1.000`, `p = 1.97e-4`) show zero overlap across independent laboratories, and malignant vs host macrophage IFN/ISG tone correlates across 22 studies (Pearson `r = 0.878`, `p = 8.17e-8`; Spearman `rho = 0.904`, `p = 8.03e-9`). Opposite sign changes across compartments rule out ambient tumor RNA spillover for `Spp1` and `Fn1`, whereas broad immune cell proportions and CD8+ T cell exhaustion do not differ significantly (`p = 0.27` to `0.95`). Because these cross-study comparisons are observational, unmeasured inter-laboratory covariates (supplier geography, mouse substrain, microbiome, and dissociation protocol) can still contribute; causal separation requires side-by-side in vivo testing of authenticated stocks within a single facility.

## 1. Introduction and Scope

MC38 is one of the most widely used syngeneic C57BL/6 mouse tumor models in preclinical immuno-oncology, especially for evaluating PD-1/PD-L1 and CTLA-4 checkpoint blockade, innate-sensing agonists, oncolytic viruses, and macrophage-targeting therapies. In December 2026, Anthropic's Claude Conjecture #290 proposed that public sequencing datasets labeled MC38 originate from multiple unrelated tumors, and Costa (2026) independently replicated and formalized this finding across 128 bulk RNA-seq, WES, and WGS studies in the open-source MIT-licensed tool `mc38id` (`gustavolac/mc38id`). That work defined four main lineages: `MC38-A` (`Ptpn11 G503V`), `MC38-B` (`Kras G12C`, sharing roughly 500 somatic mutations with public `MCA205` fibrosarcoma libraries), `MC38-C` (`Kras G13R`), and `MC38-D` (`Apc`-mutant epithelial).

Two open questions directly affect preclinical immuno-oncology interpretation:

1. **Single-cell genotyping generalizability.** Cross-linking the 128 studies in `mc38id` against 282 MC38 single-cell RNA-seq GEO Series yields only 6 direct BioProject overlaps (over 95% of public MC38 scRNA-seq cohorts are ungenotyped). Because 10x Chromium 3' scRNA-seq piles reads near the poly(A) tail and sequences host-immune-rich mixtures, bulk depth thresholds may fail systematically on 10x libraries. A low-depth scRNA-seq calling rule requires independent out-of-sample validation without parameter recalibration, including biological replicates and non-MC38 negative controls.
2. **In vivo single-cell TME divergence.** Bulk tumor RNA-seq conflates malignant transcripts with host immune and stromal cells. Single-cell data allow testing whether `MC38-A`, `MC38-B`, and `MC38-C` associate with distinct malignant programs and distinct transcriptional states in genetically identical C57BL/6 host macrophages and T cells across independent laboratories.

This study builds directly on and credits `gustavolac/mc38id` (panel v3 and `kcount`) without duplicating its k-mer panel, applies strict study-level inference (zero cell-level pseudoreplication), separates discovery from held-out validation, and frames all cross-laboratory biological differences strictly as observational associations rather than proven causal effects.

## 2. Methods

### 2.1 Discovery Census (40 Cohorts) and Frozen Out-of-Sample Classifier Validation (29 Runs)

We queried NCBI GEO (`gds`) for murine MC38 scRNA-seq series (`N = 282` GSE records; 182 with `MTX`/`H5` matrices and BioProjects) and selected a discovery panel of 40 independent 2022 to 2026 cohorts (36 nominally whole-tumor/TME cohorts plus 4 explicitly `CD45+`-sorted controls). For each cohort, one representative control or baseline MC38 tumor cDNA (`R2`) FASTQ file was streamed from ENA (`http://ftp.sra.ebi.ac.uk`, up to 140 MB compressed, ~1.0 to 3.3 million 10x reads; pass 2 up to 220 MB for borderline `GSE335282` and `GSE314521`) into compiled `kcount` with `mc38id` panel v3 31-mers.

We compared two classification rules on identical k-mer counts:

- **Default `mc38id` bulk rule:** `depth >= 8` (`ref + alt`), `alt >= 2`, `>= 10` evaluable sites, and `>= 30%` detected sites.
- **Frozen 10x low-depth Fisher exact rule:** Over all covered sites (`ref + alt >= 1`), count sites with `alt >= 1` for each candidate lineage (`A_T` for `MC38-A`, `Bp + BM` for `MC38-B`, `C` for `MC38-C`, `Q` for `MC38-D`, `CT26`, and `Mp + BM` for `MCA205`) versus all non-overlapping background panels via one-sided Fisher exact test. A call requires `p < 1e-4` and `>= 5` foreground sites; every `MC38-B` call was also verified to have positive `MC38-B`-private `Bp` sites and background-level `MCA205`-private `Mp` sites.

To test out-of-sample generalization **without recalibrating any parameter**, we froze `score_10x()` and ran it on **29 completely new ENA runs** across three independent arms:

- **Arm A (14 unseen MC38 scRNA-seq cohorts, 2020 to 2026):** BioProjects never included in the 40-cohort discovery panel (`GSE316313`, `GSE277030`, `GSE318313`, `GSE307699`, `GSE304565`, `GSE298348`, `GSE206378`, `GSE194209`, `GSE179936`, `GSE178941`, `GSE160400`, `GSE182650`, `GSE237612`, `GSE330826`).
- **Arm B (9 independent biological replicate SRRs):** A second unexamined sample run from 9 already-called discovery studies (`3 MC38-A`, `4 MC38-B`, `2 MC38-C`) to test replicate reproducibility.
- **Arm C (6 non-MC38 specificity controls):** Libraries containing zero MC38 tumor cells (`CT26` bulk/spheroid `SRR28974598`, `CT26` `CD45+`-sorted 10x `SRR40795064`, `LLC` `CD45+` 10x `SRR40795024`, `B78` melanoma 10x `SRR30361439`, tumor-draining lymph node `SRR32332096`, and spleen `SRR34547135`).

### 2.2 Single-Cell Harmonization, Lineage-Agnostic Malignant Gating, and Zero-Shot TME Replication

We harmonized 29 discovery matrices (18 GEO studies, 343,679 QC cells) and subsequently downloaded 8 control matrices from the 6 in vivo unseen held-out Arm A studies (`3 MC38-A`: `GSE316313`, `GSE307699`, `GSE160400`; `3 MC38-B`: `GSE298348`, `GSE330826`, `GSE206378`; 66,937 QC cells; combined 37 libraries, 24 studies, 410,616 QC cells). Every library underwent identical QC (`>= 500` UMIs, `>= 300` detected genes, `< 20%` `mt-` UMI fraction), `log1p(CP10K)` normalization, and deterministic canonical lineage scoring (`TAM_Mono`, `DC`, `Neutrophil`, `CD8_T`, `CD4_Treg`, `NK`, `T_NK`, `B_Plasma`, `Endothelial`, strict host `CAF_Host`).

To prevent sarcoma-like mesenchymal tumor cells from being misclassified as host CAFs, malignant comparisons were anchored on a **lineage-agnostic pure malignant gate**: non-immune, non-endothelial, strictly proliferating cells (`Mki67 > 0` or `Top2a > 0` or `Birc5 > 0`, `N = 77,357` discovery + `22,317` held-out = `99,674` cycling malignant cells), verified against `malignant_all`.

### 2.3 Study-Level Inference and Confounding Controls

Every sample was empirically stratified as `whole_tumor` (`< 85%` immune cells) or `cd45_sorted` (`>= 85%` immune cells). All statistics were computed on **independent study (`GSE`) means** (zero cell-level pseudoreplication). Discovery screening tested 75 tracked genes across 17 baseline studies (`6 MC38-A` vs `8 to 9 MC38-B`) via two-sided Mann-Whitney U, Cliff's delta, and Benjamini-Hochberg FDR. Zero-shot held-out replication tested the 9 pre-specified discovery markers/modules (`mal_Mmp2`, `mal_Isg15`, `mal_Ifit1`, `mal_IFN`, `tam_Arg1`, `tam_Spp1`, `tam_Fn1`, `tam_Cxcl10`, `tam_IFN`) on the 6 unseen studies (`3 MC38-A` vs `3 MC38-B`) with no parameter changes. We enforced three explicit confounding controls: stratum-matched whole-tumor comparison (`5 vs 5`), within-`MC38-B` sorting invariance (`whole_tumor` vs `cd45_sorted`), and cross-compartment ambient-RNA spillover checks.

## 3. Results

### 3.1 Discovery Genotyping Census and Frozen Out-of-Sample Classifier Validation

In the 40-cohort discovery census (36 intact streams, 4 ENA truncations; Figure 1A), default bulk `mc38id` thresholds missed **16 of 18 (88.9%)** callable 10x libraries, calling only `GSE186753` (`MC38-C`) and `GSE284681` (`B/MCA205-shared`). The 10x Fisher rule called all **18 of 18** (`9 MC38-B`, `7 MC38-A`, `2 MC38-C`; `p = 2.2e-5` to `8.0e-91`), with 0% false positives on high-depth host-only libraries (`GSE306115`, `GSE289410`, `GSE251735`, `hk = 433` to `593`) and successful tumor lineage recovery in `CD45+`-sorted libraries down to **0.15% to 5.2%** malignant carryover (Figure 1B). It also flagged a GEO metadata discrepancy in `GSE349032` (labeled `CD45+`-sorted, empirically **44.4% to 45.0%** malignant).

Evaluating the **exact frozen classifier** on 29 independent validation runs confirmed out-of-sample generalization without retuning (Figure 4A, Table 1):

- **Arm B (Biological Replicates): 9 of 9 (100.0%) exact lineage concordance** (`3/3 MC38-A`, `4/4 MC38-B`, `2/2 MC38-C`, `p = 1.4e-7` to `1.6e-104`). Default bulk `mc38id` still returned `insufficient_coverage` on 4 of 9 replicates (`3/3 MC38-A` and `GSE299896_rep2`) and returned only `B/MCA205-shared` on the remaining 3 `MC38-B` replicates, while independently confirming `GSE228560_rep2` as `MC38-C`.
- **Arm C (Non-MC38 Negative / Specificity Controls): 6 of 6 (100.0%) specificity, 0% false positives.** Neither `LLC` (`SRR40795024`, 3.26M reads), `B78` melanoma (`SRR30361439`), draining lymph node (`SRR32332096`, 3.28M reads), nor spleen (`SRR34547135`, 2.03M reads) triggered any false-positive lineage call (`p = 1.0`). Both `CT26` controls were called `CT26`, including the `CD45+`-sorted 10x `CT26` library `SRR40795064` (`24/102` `CT26` sites, `p = 1.3e-18`, where bulk `mc38id` returned `insufficient_coverage`).
- **Arm A (14 Completely Unseen MC38 Cohorts, 13 intact streams):** The frozen classifier called **7 of 7 callable unseen cohorts** (`4 MC38-A`: `GSE316313`, `GSE307699`, `GSE237612`, `GSE160400`; `3 MC38-B`: `GSE298348`, `GSE330826`, `GSE206378`; `p = 9.2e-12` to `4.9e-36`). Default bulk `mc38id` missed **6 of 7 (85.7%)**, matching the discovery 88.9% miss rate. Across all **26 confirmed MC38 scRNA-seq cohorts** (54 screened, including bulk-paired `GSE282507`), `MC38-B` comprises **13/26 (50.0%)**, `MC38-A` **11/26 (42.3%)**, and `MC38-C` **2/26 (7.7%)**.

| Validation Arm | Runs Tested | Stream OK | Frozen 10x Result | Default Bulk `mc38id` Result |
| - | - | - | - | - |
| Arm A: Unseen MC38 cohorts (2020 to 2026) | 14 | 13 | 7/7 callable recovered (4 A, 3 B; p <= 9.2e-12) | 1/7 called (85.7% missed) |
| Arm B: Biological replicates (A, B, C) | 9 | 9 | 9/9 (100%) exact lineage concordance | 4/9 missed; 3/4 B only B/MCA205-shared |
| Arm C: Non-MC38 specificity controls | 6 | 6 | 6/6 (100%) specificity: 0/6 MC38 FP, 2/2 CT26 | 0/6 MC38 FP; missed CD45+ CT26 (1/2) |

### 3.2 Discovery Malignant and Host Macrophage Associations (17 Baseline Studies)

Across the 17 discovery baseline studies (`6 MC38-A`, `9 MC38-B`, `2 MC38-C`; Figure 2):

1. **Malignant cell identity (`malignant_cycling`, `n = 6 MC38-A`, `8 MC38-B`, `2 MC38-C`):** Both `MC38-A` and `MC38-B` lack canonical intestinal epithelial expression (`Epithelial_Intestinal` mean `0.003` in both, `p = 1.00`), whereas both independent `MC38-C` studies express `Krt8` (`0.166` and `0.393` vs `<= 0.004` in `MC38-A` and `0.000` in all 8 `MC38-B` studies). Relative to `MC38-A`, `MC38-B` cycling malignant cells show higher mesenchymal/sarcoma scores (`1.128` vs `0.845`, `p = 0.020`), led by **`Mmp2`** with zero study overlap (`1.207` vs `0.217`, Cliff's `d = +1.000`, `p = 0.0007`, BH-FDR = `0.033`), alongside lower constitutive IFN/viral-mimicry expression (`IFN_ISG_ViralMimicry` `0.238` vs `0.550`, `p = 0.0127`; **`Isg15`** `0.309` vs `1.009`, FDR = `0.033`; **`Ifit1`** `0.073` vs `0.303`, FDR = `0.033`).
2. **Host C57BL/6 macrophage associations (`TAM_Mono`, `n = 6 MC38-A`, `9 MC38-B`, `2 MC38-C`):** In genetically identical host macrophages, `MC38-B` studies co-occur with higher **`Arg1`** (`1.535` vs `0.400`, `3.8x`, Cliff's `d = +1.000`, `p = 0.0004`, FDR = `0.015`), **`Vim`** (`3.323` vs `2.309`, `d = +1.000`, `p = 0.0004`, FDR = `0.015`), **`Spp1`** (`1.755` vs `0.745`, `2.4x`, `d = +0.926`, `p = 0.0016`, FDR = `0.024`), and **`Fn1`** (`1.925` vs `0.818`, `2.4x`, `d = +0.926`, `p = 0.0016`, FDR = `0.024`), alongside lower **`Cxcl10`** (`0.593` vs `1.266`, `2.1x` lower, `d = -0.963`, `p = 0.0008`, FDR = `0.020`) and lower TAM `IFN_ISG_ViralMimicry` (`0.362` vs `0.721`, `p = 0.0176`). All five primary markers replicate in the held-out anti-PD-1 `MC38-A` cohort `GSE314521` (`Mmp2 = 0.110` to `0.148`, `Isg15 = 1.590` to `1.791`, TAM `Arg1 = 0.815` to `0.851`, `Spp1 = 0.419` to `0.445`, `Cxcl10 = 1.395` to `1.611`).

### 3.3 Zero-Shot Replication in 6 Completely Unseen Studies and 24-Study Meta-Summary

Testing all 9 pre-specified markers and modules on the **6 completely unseen held-out in vivo studies** (`3 MC38-A`: `GSE316313`, `GSE307699`, `GSE160400`; `3 MC38-B`: `GSE298348`, `GSE330826`, `GSE206378`; `66,937` new QC cells; Figure 4B, Table 2) yielded **9 of 9 (100%) directional replication** and **7 of 9 zero-overlap (`3/3 vs 3/3`, `AUROC = 1.00`, exact two-sided Mann-Whitney `p = 0.1000`, the theoretical minimum for `3 vs 3`)**:

- Unseen malignant `Mmp2`: `MC38-A` `0.085, 0.097, 0.468` (mean `0.217`) vs `MC38-B` `1.029, 1.115, 1.179` (mean `1.108`).
- Unseen malignant `Isg15`: `MC38-A` `1.430, 1.649, 1.890` (mean `1.656`) vs `MC38-B` `0.124, 0.296, 0.480` (mean `0.300`).
- Unseen malignant `Ifit1`: `MC38-A` `0.324, 0.378, 0.388` (mean `0.363`) vs `MC38-B` `0.044, 0.069, 0.091` (mean `0.068`).
- Unseen host TAM `Arg1`: `MC38-A` `0.072, 0.369, 0.575` (mean `0.339`) vs `MC38-B` `1.328, 1.653, 2.090` (mean `1.690`).
- Unseen host TAM `Spp1`: `MC38-A` `0.460, 0.476, 1.171` (mean `0.702`) vs `MC38-B` `1.677, 1.690, 1.693` (mean `1.687`).
- Unseen host TAM `Fn1`: `MC38-A` `0.171, 0.532, 1.243` (mean `0.649`) vs `MC38-B` `1.752, 1.807, 2.419` (mean `1.993`).
- Unseen host TAM `Cxcl10`: `MC38-A` mean `1.451` vs `MC38-B` mean `0.545` (`p = 0.2000`, direction matched).

Pooling discovery and held-out baseline studies (`23` baseline studies, `9 MC38-A` vs `11 to 12 MC38-B`, `410,616` total QC cells across 24 studies) strengthens every primary association (Table 2): host TAM **`Arg1`** (`AUROC = 1.000`, `p = 1.43e-4`), host TAM **`Vim`** (`AUROC = 1.000`, `p = 1.43e-4`), and malignant **`Mmp2`** (`AUROC = 1.000`, `p = 1.97e-4`) maintain **zero overlap across all 20 to 21 independent laboratories**, while malignant `Isg15` and `Ifit1` (`AUROC = 0.990`, `p = 2.66e-4`), TAM `Fn1` (`AUROC = 0.972`, `p = 3.32e-4`), TAM `Spp1` (`AUROC = 0.963`, `p = 4.35e-4`), and TAM `Cxcl10` (`AUROC = 0.926`, `p = 1.22e-3`) separate cleanly.

| Compartment | Gene / Module | Discovery B minus A (FDR) | Held-Out 3v3 B minus A (exact p) | Combined 9v11/12 Mean A vs B | Combined Cliff's d (AUROC) | Combined MWU p |
| - | - | - | - | - | - | - |
| Malignant (cyc) | Mmp2 | +0.990 (0.033) | +0.891 (0.100, 3/3 vs 3/3) | 0.217 vs 1.180 | +1.000 (1.000) | 1.97e-04 |
| Malignant (cyc) | Isg15 | -0.700 (0.033) | -1.356 (0.100, 3/3 vs 3/3) | 1.225 vs 0.306 | -0.980 (0.990) | 2.66e-04 |
| Malignant (cyc) | Ifit1 | -0.230 (0.033) | -0.295 (0.100, 3/3 vs 3/3) | 0.323 vs 0.072 | -0.980 (0.990) | 2.66e-04 |
| Malignant (cyc) | IFN_ISG module | -0.311 (p=0.013) | -0.443 (0.100, 3/3 vs 3/3) | 0.605 vs 0.248 | -0.859 (0.929) | 1.42e-03 |
| Host TAM_Mono | Arg1 | +1.135 (0.015) | +1.351 (0.100, 3/3 vs 3/3) | 0.380 vs 1.574 | +1.000 (1.000) | 1.43e-04 |
| Host TAM_Mono | Vim | +1.015 (0.015) | +0.994 (0.100, 3/3 vs 3/3) | 2.299 vs 3.307 | +1.000 (1.000) | 1.43e-04 |
| Host TAM_Mono | Fn1 | +1.107 (0.024) | +1.344 (0.100, 3/3 vs 3/3) | 0.761 vs 1.942 | +0.944 (0.972) | 3.32e-04 |
| Host TAM_Mono | Spp1 | +1.010 (0.024) | +0.985 (0.100, 3/3 vs 3/3) | 0.730 vs 1.738 | +0.926 (0.963) | 4.35e-04 |
| Host TAM_Mono | Cxcl10 | -0.673 (0.020) | -0.907 (0.200, dir match) | 1.328 vs 0.581 | -0.852 (0.926) | 1.22e-03 |

### 3.4 Cross-Compartment IFN Coupling, Confounding Controls, and Honest Nulls

Across all 22 baseline studies with both compartments represented (16 discovery + 6 held-out; Figure 3A), malignant `IFN_ISG_ViralMimicry` tone tightly correlates with host macrophage `IFN_ISG_ViralMimicry` tone (Pearson `r = +0.878`, `p = 8.17e-8`; Spearman `rho = +0.904`, `p = 8.03e-9`). Three technical controls narrow possible artifacts:

1. **Sorting invariance:** Within discovery `MC38-B`, `whole_tumor` (`n = 5`) and `cd45_sorted` (`n = 4`) studies show no systematic shift in TAM `Arg1` (`1.616` vs `1.433`, `p = 0.56`), `Spp1` (`1.611` vs `1.934`, `p = 0.56`), `Fn1` (`1.826` vs `2.049`, `p = 0.56`), `Cxcl10` (`0.617` vs `0.563`, `p = 0.56`), `Ifit1` (`p = 0.90`), or `Isg15` (`p = 0.41`). Stratum-matched `5 vs 5` whole-tumor discovery studies preserve exact `p = 0.0079` for TAM `Arg1`, `Spp1`, `Vim`, `Cxcl10`, and malignant `Mmp2`.
2. **Ambient-RNA spillover audit (Figure 3B):** `Spp1` (`-0.35` in malignant cells vs `+1.01` in host TAMs) and `Fn1` (`-0.32` in malignant cells vs `+1.11` in host TAMs) **invert sign** across compartments, ruling out tumor ambient RNA spillover for TAM `Spp1`/`Fn1` elevation. Conversely, low-level `Arg1` in `MC38-B` CD8+ T cells (`0.273`) and malignant cells (`0.085`) relative to host TAMs (`1.588`), and low-level `Mmp2` in TAMs (`0.200`) relative to malignant cells (`1.210`), are consistent with 5% to 18% ambient RNA spillover from the dominant expressing compartment.
3. **Null findings:** Broad immune lineage fractions (as % of immune cells) do **not** differ significantly between `MC38-A` and `MC38-B` (`TAM_Mono` `p = 0.86`, `CD8_T` `p = 0.78`, `CD4_Treg` `p = 0.95`, `DC` `p = 0.95`, `Neutrophil` `p = 0.95`, `NK` `p = 0.95`). CD8+ T cell exhaustion (`p = 0.53`) and `Tcf7` stemness (`p = 0.69`) likewise show no lineage separation. Paired within-study anti-PD-1 arms (`GSE298274` `MC38-A` and `GSE228560` `MC38-C`) both showed `+3.9%` to `+4.1%` CD8+ T cell expansion, but `n = 1` study per lineage precludes cross-lineage ICB delta testing.

## 4. Discussion, Confounding Caveats, and Recommendations

The central practical takeaway is clear: half (50.0%, 13/26) of the confirmed public MC38 scRNA-seq cohorts audited here are `MC38-B` (`Kras G12C`), yet published manuscripts uniformly refer to `MC38-A`, `MC38-B`, and `MC38-C` as a single "MC38 colon adenocarcinoma" model. Notably, three `MC38-B` studies in our discovery and held-out panels specifically investigated macrophage `Spp1` (`GSE296902`, `GSE298348`) or cGAS-STING / type-I IFN signaling (`GSE299896`), the exact axes that diverge most sharply between `MC38-B` and `MC38-A` cohorts.

**Critical observational limitations must be emphasized.** Although the out-of-sample zero-shot replication across 6 unseen studies (`AUROC = 1.00` on 7/9 pre-specified markers) and 20 to 21 combined studies rules out overfitting or single-cohort flukes, **this audit remains an observational cross-laboratory comparison**. As documented by Costa (2026) in bulk RNA-seq, `MC38-A` and `MC38-B` have non-uniform geographic and vendor distributions across laboratories. Inter-laboratory factors that could partially covary with lineage distribution include animal facility microbiome, C57BL/6J vs C57BL/6N host substrain, tumor implantation cell dose, harvest day, enzymatic dissociation protocol, and 10x kit chemistry. Furthermore, `MC38-C` is represented by only two studies (`GSE186753`, which received intratumoral HSV-2 vector, and `GSE228560`), so `MC38-C` observations are strictly hypothesis-generating. Definitive causal proof that tumor genotype alone drives the `Arg1`/`Spp1`/`Fn1`/`Cxcl10`/`Isg15` macrophage shift requires implanting authenticated `MC38-A`, `MC38-B`, and `MC38-C` stocks side by side into littermate C57BL/6J mice within a single facility under a shared dissociation and sequencing protocol.

**Practical recommendations:**

1. Authenticate MC38 stocks prior to in vivo experiments via `mc38id` or driver genotyping (`Ptpn11 G503V` for `MC38-A`, `Kras G12C` for `MC38-B`, `Kras G13R` for `MC38-C`) and report the lineage in Methods.
2. When auditing public 10x 3' scRNA-seq datasets (including `CD45+`-sorted libraries), use low-depth Fisher exact testing (`d >= 1, a >= 1`) over the `mc38id` v3 k-mer panel rather than default bulk depth cutoffs (`d >= 8`).
3. Avoid pooling or directly comparing baseline macrophage (`Arg1`/`Spp1`/`Fn1`/`Cxcl10`) or innate-IFN phenotypes across unauthenticated MC38 single-cell studies.

## 5. Attribution and Reproducibility

This work builds directly on Anthropic's Claude Conjecture #290 (`conjectures.claude.com`) and Costa GGL (2026), `mc38id` (`https://github.com/gustavolac/mc38id`, MIT license), using `mc38id` panel v3 and `kcount` without modification. Code is licensed under MIT and manuscript/figures/derived summary tables under CC BY 4.0; primary sequencing reads and count matrices remain subject to their original NCBI GEO/SRA archive terms (`24` harmonized cohorts: `GSE160400`, `GSE186753`, `GSE206378`, `GSE220635`, `GSE222002`, `GSE228560`, `GSE238084`, `GSE246923`, `GSE264082`, `GSE282507`, `GSE284681`, `GSE289532`, `GSE296902`, `GSE298274`, `GSE298348`, `GSE299896`, `GSE307699`, `GSE314521`, `GSE316313`, `GSE330826`, `GSE331406`, `GSE335282`, `GSE348233`, `GSE349032`).

![Figure 1: MC38 Lineage Census Across 40 Discovery 10x scRNA-seq Cohorts](figures/fig1_census_and_10x_calibration.png)

![Figure 2: Discovery Study-Level Malignant and Host TAM Associations](figures/fig2_malignant_and_tam_polarization.png)

![Figure 3: Cross-Compartment IFN/ISG Coupling (22 Studies) and Ambient-RNA Audit](figures/fig3_cross_compartment_coupling_and_controls.png)

![Figure 4: Independent Frozen Held-Out Validation and Zero-Shot TME Replication](figures/fig4_heldout_validation.png)
