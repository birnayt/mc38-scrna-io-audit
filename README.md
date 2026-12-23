# MC38 Single-Cell Immunotherapy and TME Lineage Audit (`mc38-scrna-io-audit`)

**Independent single-cell immuno-oncology audit of Mouse MC38 tumor lineages (`MC38-A` vs `MC38-B` vs `MC38-C`), extending Anthropic Claude Conjecture #290 and `gustavolac/mc38id` (Costa 2026) across 40 public 10x scRNA-seq cohorts and 343,679 harmonized single cells.**

- **Author:** Lucas Farias Rodrigues (`birnayt`), ORCID [0009-0006-5816-4771](https://orcid.org/0009-0006-5816-4771)
- **Manuscript:** [MANUSCRIPT.md](MANUSCRIPT.md) | [MANUSCRIPT.pdf](MANUSCRIPT.pdf)
- **Built on and crediting:** [Anthropic Claude Conjecture #290](https://conjectures.claude.com) and [`gustavolac/mc38id`](https://github.com/gustavolac/mc38id) (MIT license)

## Key Measured Findings

1. **10x scRNA-seq genotyping calibration (`40` public 2022 to 2026 GEO cohorts):**
   - Default `mc38id` bulk depth cutoffs (`depth >= 8`, `>= 10` sites) return `insufficient_coverage` on **16 of 18 (88.9%)** callable 10x 3' scRNA-seq streams (`140 MB` cDNA slice) due to 3'-UTR read bias and immune dilution.
   - A low-depth Fisher exact rule (`depth >= 1, alt >= 1, p < 1e-4, >= 5` sites) over the exact same `mc38id` v3 k-mer panel recovers **18 of 18 (100%)** callable cohorts with **0% false positives** on high-depth host-only immune libraries (`hk = 433` to `593`), and detects tumor lineage even in FACS-sorted `CD45+` libraries down to **0.15% to 5.2%** malignant carryover (`GSE331406`, `GSE296902`, `GSE299896`, `GSE348233`, `GSE228560`).
   - Among confirmed cohorts in this 2022 to 2026 scRNA-seq IO sample, **`MC38-B` (`Kras G12C`) is the majority lineage**: `10 MC38-B` (9 directly called + 1 bulk-paired `GSE282507`), `7 MC38-A` (`Ptpn11 G503V`), and `2 MC38-C` (`Kras G13R`).
   - **Metadata discrepancy audit:** `GSE349032` is labeled on GEO as `CD45+`-sorted, yet both control libraries empirically contain **44.4% to 45.0%** cycling malignant cells.

2. **Study-level single-cell TME audit (`29` GSM libraries, `18` GEO studies, `343,679` QC cells, zero cell-level pseudoreplication):**
   - **Malignant cell identity (`Mki67+/Top2a+/Birc5+ Ptprc-` pure cycling gate):** Neither `MC38-A` nor `MC38-B` expresses intestinal epithelial markers (`Epcam`, `Krt8`, `Krt18`, `Cdx2`, `Vil1` module mean `0.003` in both), whereas `MC38-C` uniquely expresses `Krt8` (`0.166` to `0.393`). `MC38-B` strongly upregulates sarcoma ECM protease **`Mmp2`** (`1.207` vs `0.217`, Cliff's `d = +1.000`, `p = 0.0007`, BH-FDR `= 0.033`) and suppresses constitutive IFN/viral-mimicry genes **`Isg15`** (`0.309` vs `1.009`, `p = 0.0013`, FDR `= 0.033`) and **`Ifit1`** (`0.073` vs `0.303`, `p = 0.0013`, FDR `= 0.033`).
   - **Non-cell-autonomous host C57BL/6 macrophage (`TAM_Mono`) polarization:** Genetically identical host macrophages in `MC38-B` tumors show **100% non-overlapping study-level elevation of `Arg1`** (`1.535` vs `0.400`, Cliff's `d = +1.000`, `p = 0.0004`, FDR `= 0.015`), **`Spp1`** (`1.755` vs `0.745`, `p = 0.0016`, FDR `= 0.024`), **`Fn1`** (`1.925` vs `0.818`, `p = 0.0016`, FDR `= 0.024`), and **`Vim`** (`3.323` vs `2.309`, `p = 0.0004`, FDR `= 0.015`), alongside **2.1x lower `Cxcl10`** (`0.593` vs `1.266`, `p = 0.0008`, FDR `= 0.020`).
   - **Cross-compartment IFN coupling & anti-spillover proof:** Malignant IFN/ISG tightly predicts host TAM IFN/ISG across 16 independent studies (Pearson `r = 0.907`, `p = 1.28e-6`; Spearman `rho = 0.912`, `p = 8.82e-7`). `Spp1` and `Fn1` **invert sign** across malignant vs TAM compartments, ruling out ambient tumor RNA spillover, and all effects hold in stratum-matched whole-tumor cohorts (`5 vs 5`, exact `p = 0.0079`) and held-out `MC38-A` anti-PD-1 replicates (`GSE314521`).
   - **Honest null findings:** Broad immune lineage fractions (`p = 0.27` to `0.95`) and CD8+ T cell exhaustion/stemness (`p = 0.53` to `0.69`) do not differ significantly between `MC38-A` and `MC38-B`.

## Repository Structure

```
data/
  audit_summary.json                     Headline census and correlation metrics
  census_40_cohorts.csv                  40-cohort 10x genotyping census table
  harmonized_29_samples.csv              Sample-level QC, cell fractions, and pseudobulk scores
  baseline_17_studies.csv                Study-level collapsed baseline table (zero pseudoreplication)
  de_study_level_malignant_cycling.csv   75-gene BH-FDR table (pure cycling malignant cells)
  de_study_level_malignant_all.csv       75-gene BH-FDR table (all malignant cells)
  de_study_level_host_tam_mono.csv       75-gene BH-FDR table (host macrophages/monocytes)
  de_study_level_host_cd8_t.csv          75-gene BH-FDR table (host CD8+ T cells)
figures/
  fig1_census_and_10x_calibration.{png,pdf}
  fig2_malignant_and_tam_polarization.{png,pdf}
  fig3_cross_compartment_coupling_and_controls.{png,pdf}
scripts/
  make_figures.py                        Regenerates all 3 publication figures from data/
  verify_numbers.py                      Cross-checks every manuscript claim against data/ and checks typography
MANUSCRIPT.md / MANUSCRIPT.pdf           Full manuscript (100% reproducible)
CITATION.cff                             Citation metadata
LICENSE                                  MIT (code) + CC BY 4.0 (manuscript and derived tables)
```

## Quick Verification

```bash
python3 scripts/verify_numbers.py
python3 scripts/make_figures.py
```

## License and Attribution

Code is licensed under the **MIT License**; the manuscript, figures, and derived summary tables are licensed under **CC BY 4.0**. Upstream sequencing data and count matrices belong to their respective GEO/SRA authors. Please cite both this audit and [`gustavolac/mc38id`](https://github.com/gustavolac/mc38id) when using `mc38id` genotyping in single-cell workflows.
