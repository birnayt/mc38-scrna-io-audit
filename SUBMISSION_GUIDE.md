# Archiving and Sharing Guide

This guide covers optional permanent DOI archiving (Zenodo + ORCID) and social sharing for both completed Study 4B repositories:

1. **Part A (`erfad-structural-audit`):** `https://github.com/birnayt/erfad-structural-audit` (Release `v1.0.0`)
2. **Part B (`mc38-scrna-io-audit`):** `https://github.com/birnayt/mc38-scrna-io-audit` (Release `v1.0.0`)

## Zenodo DOI Archiving (~5 min each)

- **Title (Part B):** Hidden Tumor Lineage Heterogeneity Reshapes Host Macrophage Polarization and Interferon Tone Across Public MC38 Single-Cell Immunotherapy Cohorts
- **Author:** Lucas Farias Rodrigues (`ORCID: 0009-0006-5816-4771`)
- **License:** CC BY 4.0 (manuscript, figures, derived tables) / MIT (code)
- **Upload:** Attach `MANUSCRIPT.pdf`, `SHA256SUMS.txt`, and the GitHub `v1.0.0` release tarball (contains derived summary CSVs only; no raw third-party GEO/SRA sequencing files are redistributed).
- **Related identifiers:** Link to `https://github.com/birnayt/mc38-scrna-io-audit` and cite `https://github.com/gustavolac/mc38id` (Costa 2026).

## Draft Technical Post (X / Bluesky / r/bioinformatics)

We audited 40 public 2022 to 2026 MC38 10x scRNA-seq immunotherapy cohorts using `mc38id` v3 k-mers and harmonized 343,679 single cells across 18 independent studies (zero cell-level pseudoreplication). Two practical findings for preclinical immuno-oncology:

1. Default bulk `mc38id` depth cutoffs miss 16 of 18 callable 10x scRNA-seq libraries due to 3'-end read bias, whereas a simple low-depth Fisher exact test over the same k-mer panel recovers 18/18 (even down to 0.15% carryover in CD45+-sorted libraries). Over half of the confirmed 2022 to 2026 scRNA-seq IO cohorts used `MC38-B` (`Kras G12C`), not `MC38-A` (`Ptpn11 G503V`).
2. Across independent laboratories, `MC38-B` cycling tumor cells upregulate sarcoma ECM `Mmp2` (Cliff's d = +1.00, FDR = 0.033) and lose constitutive `Isg15`/`Ifit1` viral-mimicry tone (FDR = 0.033). Genetically identical C57BL/6 host macrophages infiltrating `MC38-B` tumors shift across every study toward `Arg1`-high (3.8x, Cliff's d = +1.00, FDR = 0.015), `Spp1`-high (2.4x, FDR = 0.024), `Fn1`-high (2.4x, FDR = 0.024), and `Cxcl10`-low (2.1x lower, FDR = 0.020), while broad immune lineage fractions do not differ.

Full code, study-level tables, and manuscript: https://github.com/birnayt/mc38-scrna-io-audit (crediting Anthropic Claude Conjecture #290 and Gustavo Costa's `mc38id`).
