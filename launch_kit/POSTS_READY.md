# Ready-to-Post Drafts for `mc38-scrna-io-audit` (v1.1.0)

All drafts use strictly observational language, credit Anthropic Claude Conjecture #290 and Gustavo Costa's `mc38id`, and contain zero forbidden dashes. Replace `[PREPRINT_URL]` once Preprints.org/Zenodo DOIs are live (or link directly to the GitHub repo).

## 1. X / Twitter Single Post (276 chars)

We audited 54 public MC38 10x scRNA-seq cohorts via mc38id and harmonized 410,616 cells across 24 studies (study-level stats). Half are MC38-B (Kras G12C), which associates with 3.8x higher host TAM Arg1, 2.4x higher Spp1, and 3x lower IFN/ISG tone: https://github.com/birnayt/mc38-scrna-io-audit

## 2. X / Twitter 4-Post Thread (each <= 280 chars)

**Post 1:**
Public "MC38" mouse tumor datasets actually span 4 unrelated tumors (Claude Conjecture #290; @gustavolac mc38id). We asked what this means for single-cell immuno-oncology across 54 public 10x scRNA-seq cohorts and 410,616 cells (24 studies). [attach social_card_16x9.png]

**Post 2:**
First, bulk mc38id cutoffs (depth>=8) miss ~87% of 10x 3' scRNA-seq runs due to 3'-end bias. A frozen low-depth Fisher test on the same v3 k-mers generalizes cleanly on 29 new runs: 9/9 biological replicates, 6/6 non-MC38 neg controls (0% FP), and 7/7 unseen cohorts.

**Post 3:**
Across 24 independent studies (zero cell-level pseudoreplication), MC38-B (50% of confirmed scRNA cohorts) associates with high malignant Mmp2 (AUROC 1.00), low Isg15/Ifit1, and host C57BL/6 TAMs shifted toward Arg1-high (AUROC 1.00), Spp1-high (0.96), and Cxcl10-low (0.93).

**Post 4:**
All 9 markers replicate zero-shot in 6 completely unseen studies (7/9 with zero overlap, 3/3 vs 3/3), and Spp1/Fn1 invert sign across compartments (ruling out tumor ambient spillover). Important caveat: cross-lab observational, needs littermate side-by-side testing. https://github.com/birnayt/mc38-scrna-io-audit

## 3. Bluesky 3-Post Thread (each <= 300 chars)

**Post 1:**
Building on Claude Conjecture #290 and Gustavo Costa's mc38id, we audited 54 public MC38 10x scRNA-seq cohorts and harmonized 410,616 cells across 24 GEO studies (strictly study-level inference). Half of confirmed scRNA cohorts are MC38-B (Kras G12C), not MC38-A (Ptpn11 G503V). [attach social_card_16x9.png]

**Post 2:**
Because 10x 3' bias causes bulk mc38id thresholds to miss ~87% of scRNA-seq runs, we tested a frozen low-depth Fisher rule over the same v3 k-mers on 29 independent runs: 9/9 replicate concordance, 6/6 non-MC38 negative control specificity (0% FP), and 7/7 unseen cohorts recovered.

**Post 3:**
Across 21 MC38-A/B baseline studies (including 6 unseen held-out studies replicating 9/9 markers zero-shot), MC38-B associates with elevated malignant Mmp2 (AUROC 1.00), lower Isg15/Ifit1, and host TAMs shifted toward Arg1/Spp1/Fn1-high and Cxcl10-low. Observational across labs; code & data: https://github.com/birnayt/mc38-scrna-io-audit

## 4. Reddit (`r/bioinformatics`) Post

**Title:** Single-cell audit of 54 public MC38 scRNA-seq immunotherapy cohorts (410k cells, 24 studies): MC38-B makes up 50% and associates with divergent host macrophage Arg1/Spp1/Cxcl10 and IFN tone

Following Anthropic's Claude Conjecture #290 and Gustavo Costa's open-source `mc38id` tool (which showed bulk "MC38" datasets come from at least four unrelated mouse tumors), we ran an independent single-cell audit to answer two practical questions for immuno-oncology labs: how well k-mer genotyping works on 10x 3' scRNA-seq reads, and whether `MC38-A` (`Ptpn11 G503V`), `MC38-B` (`Kras G12C`), and `MC38-C` (`Kras G13R`) associate with systematically different tumor microenvironments in vivo.

**1. 10x genotyping calibration and frozen out-of-sample check:**
Default bulk `mc38id` depth cutoffs (`depth >= 8`, `>= 10` sites) returned `insufficient_coverage` on 16/18 discovery 10x cohorts (88.9%) due to 3'-end bias and immune dilution. A simple low-depth Fisher exact test (`depth >= 1`, `alt >= 1`, `p < 1e-4`, `>= 5` sites) over the exact same `mc38id` v3 k-mer panel recovered 18/18, including FACS-sorted `CD45+` libraries with 0.15% to 5.2% tumor carryover. Freezing all parameters with zero retuning on 29 new runs gave 9/9 biological replicate concordance, 6/6 specificity on non-MC38 controls (`CT26`, `LLC`, `B78`, lymph node, spleen; 0% MC38 false positives and 2/2 `CT26` recovery), and 7/7 unseen MC38 cohorts recovered (vs 1/7 for bulk thresholds). Across all 26 confirmed scRNA-seq cohorts, 50.0% (13/26) are `MC38-B`, 42.3% (11/26) `MC38-A`, and 7.7% (2/26) `MC38-C`.

**2. Study-level single-cell TME associations (410,616 QC cells across 24 GEO studies, zero cell-level pseudoreplication):**
In cycling malignant cells (`Mki67+/Top2a+/Birc5+ Ptprc-`), neither `MC38-A` nor `MC38-B` expresses intestinal epithelial markers, while `MC38-B` associates with elevated `Mmp2` (combined 20 studies: AUROC 1.000, `p = 1.97e-4`) and suppressed `Isg15` / `Ifit1` (AUROC 0.990, `p = 2.66e-4`). In host C57BL/6 macrophages, `MC38-B` studies associate with higher `Arg1` (combined 21 studies: AUROC 1.000, `p = 1.43e-4`), `Spp1` (AUROC 0.963, `p = 4.35e-4`), and `Fn1` (AUROC 0.972, `p = 3.32e-4`), alongside lower `Cxcl10` (AUROC 0.926, `p = 1.22e-3`). All 9 pre-specified markers replicated in the same direction in 6 completely unseen held-out studies (7/9 with zero overlap, 3/3 vs 3/3), and `Spp1`/`Fn1` invert sign across malignant vs macrophage compartments, ruling out ambient tumor RNA spillover. Broad immune lineage fractions (`p = 0.27` to `0.95`) and CD8 exhaustion (`p = 0.53`) did not differ significantly.

**Caveat:** This is an observational cross-laboratory meta-audit; unmeasured facility variables (vendor geography, microbiome, substrain, dissociation) could still contribute, so definitive causal proof requires implanting authenticated `MC38-A`/`B`/`C` stocks side by side in littermate mice at one facility.

Repository, manuscript PDF, verification scripts, and study-level tables: https://github.com/birnayt/mc38-scrna-io-audit
