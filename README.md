# MC38 Single-Cell Immunotherapy and TME Lineage Audit (`mc38-scrna-io-audit`)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25575724.svg)](https://doi.org/10.5281/zenodo.25575724)

**Archived release:** [Zenodo (10.5281/zenodo.25575724)](https://doi.org/10.5281/zenodo.25575724).

**Independent single-cell immuno-oncology audit of Mouse MC38 tumor lineages (`MC38-A` vs `MC38-B` vs `MC38-C`), extending Anthropic Claude Conjecture #290 and `gustavolac/mc38id` (Costa 2026) across 54 screened 10x scRNA-seq cohorts, 29 frozen out-of-sample validation runs, and 410,616 harmonized single cells across 24 independent GEO studies.**

- **Author:** Lucas Farias Rodrigues (`birnayt`), ORCID [0009-0006-5816-4771](https://orcid.org/0009-0006-5816-4771)
- **Version:** `v1.1.0` (with frozen out-of-sample classifier validation, negative controls, and 6-study zero-shot TME replication)
- **Manuscript:** [MANUSCRIPT.md](MANUSCRIPT.md) | [MANUSCRIPT.pdf](MANUSCRIPT.pdf)
- **Built on and crediting:** [Anthropic Claude Conjecture #290](https://conjectures.claude.com) and [`gustavolac/mc38id`](https://github.com/gustavolac/mc38id) (MIT license)

## Key Measured Findings

1. **10x scRNA-seq genotyping calibration and frozen out-of-sample validation (`54` screened cohorts + `29` independent validation runs):**
   - On 40 discovery 2022 to 2026 GEO cohorts, default `mc38id` bulk depth cutoffs (`depth >= 8`, `>= 10` sites) return `insufficient_coverage` on **16 of 18 (88.9%)** callable 10x 3' libraries. A low-depth Fisher exact rule (`depth >= 1, alt >= 1, p < 1e-4, >= 5` sites) over the exact same `mc38id` v3 k-mer panel recovers **18 of 18 (100%)**, including FACS-sorted `CD45+` libraries down to **0.15% to 5.2%** malignant carryover.
   - **Frozen validation (zero recalibration, 29 brand-new ENA runs):**
     - **Biological replicates (`Arm B`):** **9 of 9 (100%)** exact lineage concordance (`3 MC38-A`, `4 MC38-B`, `2 MC38-C`), while default bulk thresholds still missed `4 of 9` (`44.4%`).
     - **Non-MC38 specificity controls (`Arm C`):** **6 of 6 (100%)** specificity (`0/6` false-positive MC38 calls on `CT26`, `LLC`, `B78`, lymph node, and spleen; `2/2` exact `CT26` recovery including `CD45+`-sorted `CT26` at `p = 1.3e-18` where bulk `mc38id` failed).
     - **Completely unseen MC38 cohorts (`Arm A`, 14 cohorts 2020 to 2026):** **7 of 7** callable unseen cohorts recovered (`4 MC38-A`, `3 MC38-B`; default bulk rule missed **6 of 7 = 85.7%**).
   - Across all **26 confirmed MC38 scRNA-seq cohorts**, **`MC38-B` (`Kras G12C`) represents 50.0% (13/26)**, `MC38-A` (`Ptpn11 G503V`) 42.3% (11/26), and `MC38-C` (`Kras G13R`) 7.7% (2/26).

2. **Study-level single-cell TME audit and zero-shot held-out replication (`37` GSMs, `24` independent GEO studies, `410,616` QC cells, zero cell-level pseudoreplication):**
   - **Discovery (`17` baseline studies, `343,679` QC cells):** Neither `MC38-A` nor `MC38-B` cycling malignant cells (`Mki67+/Top2a+/Birc5+ Ptprc-`) express intestinal epithelial markers (module mean `0.003` in both), whereas `MC38-C` uniquely expresses `Krt8` (`0.166` to `0.393`). `MC38-B` associates with elevated malignant **`Mmp2`** (`1.207` vs `0.217`, BH-FDR `= 0.033`), suppressed **`Isg15`** (`0.309` vs `1.009`, FDR `= 0.033`) and **`Ifit1`** (`0.073` vs `0.303`, FDR `= 0.033`), and divergent host C57BL/6 macrophage (`TAM_Mono`) expression: elevated **`Arg1`** (`1.535` vs `0.400`, FDR `= 0.015`), **`Spp1`** (`1.755` vs `0.745`, FDR `= 0.024`), **`Fn1`** (`1.925` vs `0.818`, FDR `= 0.024`), **`Vim`** (`3.323` vs `2.309`, FDR `= 0.015`), and reduced **`Cxcl10`** (`0.593` vs `1.266`, FDR `= 0.020`).
   - **Zero-shot held-out replication (`6` completely unseen studies: `3 MC38-A` vs `3 MC38-B`, `66,937` new QC cells):** **9 of 9** pre-specified markers/modules replicate in the exact predicted direction, with **7 of 9 achieving zero overlap (`3/3 vs 3/3`, `AUROC = 1.00`, exact `p = 0.100`)**: malignant `Mmp2`, `Isg15`, `Ifit1`, `IFN_ISG`, and host TAM `Arg1`, `Spp1`, `Fn1`.
   - **Combined 24-study meta-summary (`9 MC38-A` vs `11 to 12 MC38-B` baseline studies):** Zero overlap across all 20 to 21 independent laboratories for host TAM **`Arg1`** (`AUROC = 1.000`, `p = 1.43e-4`), host TAM **`Vim`** (`AUROC = 1.000`, `p = 1.43e-4`), and malignant **`Mmp2`** (`AUROC = 1.000`, `p = 1.97e-4`), with strong malignant vs host TAM IFN/ISG coupling across 22 studies (Pearson `r = 0.878`, `p = 8.17e-8`; Spearman `rho = 0.904`, `p = 8.03e-9`).
   - **Explicit observational caveat and honest nulls:** Because this is a cross-laboratory observational meta-audit, unmeasured facility covariates (supplier geography, mouse substrain, microbiome, dissociation protocol) can still confound lineage associations; causal verification requires single-facility littermate experiments with authenticated stocks. Broad immune lineage fractions (`p = 0.27` to `0.95`) and CD8+ T cell exhaustion/stemness (`p = 0.53` to `0.69`) do not differ significantly between `MC38-A` and `MC38-B`.

## Repository Structure

```
data/
  audit_summary.json                     Headline discovery, held-out, and combined 24-study metrics
  census_40_cohorts.csv                  40-cohort discovery 10x genotyping census
  heldout_29_classifier_validation.csv   29-run frozen classifier validation (Arms A, B, C)
  harmonized_29_samples.csv              29 discovery GSM matrices (343,679 QC cells)
  heldout_8_samples_tme.csv              8 unseen held-out GSM matrices (66,937 QC cells)
  harmonized_37_samples_all.csv          All 37 harmonized GSM matrices (410,616 QC cells)
  baseline_17_studies.csv                17 discovery baseline study means
  baseline_23_studies_combined.csv       23 combined baseline study means (discovery + held-out)
  de_study_level_*.csv                   75-gene discovery BH-FDR tables (malignant, TAM, CD8)
  upstream_mc38id_f2fb1c7_comparison.csv 57-library comparison against upstream gustavolac/mc38id low-depth mode (f2fb1c7)
figures/
  fig1_census_and_10x_calibration.{png,pdf}
  fig2_malignant_and_tam_polarization.{png,pdf}
  fig3_cross_compartment_coupling_and_controls.{png,pdf}
  fig4_heldout_validation.{png,pdf}
launch_kit/
  social_card_16x9.png                   16:9 summary card for X / Bluesky / Reddit
  MC38ID_ISSUE_DRAFT.md                  Draft issue for gustavolac/mc38id proposing low-depth 10x mode
  POSTS_READY.md                         Verified social post drafts
scripts/
  classify_10x_low_depth.py              Standalone frozen low-depth 10x Fisher classifier over mc38id v3 kcount output
  make_figures.py                        Regenerates Figures 1 to 4 and social_card_16x9.png
  verify_numbers.py                      Verifies all v1.1.0 numbers, files, and typography
MANUSCRIPT.md / MANUSCRIPT.pdf           Full manuscript (v1.1.0)
```

## Upstream `mc38id` Low-Depth Mode Update

Following our [feature request (`gustavolac/mc38id#1`)](https://github.com/gustavolac/mc38id/issues/1), Gustavo Costa merged a built-in low-depth mode in upstream [`gustavolac/mc38id`](https://github.com/gustavolac/mc38id) (`commit f2fb1c7`) using stricter thresholds (`p < 1e-6`, `>= 5x` background fold, and `>= 3` private `Bp`/`Mp` sites at `>= 2x` ratio). We benchmarked `f2fb1c7` across all 57 cached non-empty 10x `.counts.tsv` libraries from this audit (`data/upstream_mc38id_f2fb1c7_comparison.csv`): zero discordant lineage calls and `6/6` negative-control specificity (`0/6` MC38 false positives, `2/2` `CT26` recovered). The exact frozen classifier used for `v1.1.0` is provided in [`scripts/classify_10x_low_depth.py`](scripts/classify_10x_low_depth.py).

## Quick Verification

```bash
python3 scripts/verify_numbers.py
python3 scripts/make_figures.py
python3 scripts/classify_10x_low_depth.py -h
```

## License and Attribution

Code is licensed under the **MIT License**; manuscript, figures, and derived summary tables are licensed under **CC BY 4.0**. Upstream sequencing reads and count matrices remain under their original NCBI GEO/SRA archive terms. Please cite both this audit and [`gustavolac/mc38id`](https://github.com/gustavolac/mc38id) when applying `mc38id` to single-cell RNA-seq workflows.
