# Feature Idea: Optional Low-Depth Fisher Mode (`--10x`) for 10x 3' scRNA-seq Libraries

Hi Gustavo,

Thank you for building and open-sourcing `mc38id` and for the clear working paper replicating Claude Conjecture #290.

We recently audited 54 public 10x Chromium 3' scRNA-seq MC38 cohorts (2020 to 2026) using `kcount` and `panel` v3 as part of an independent single-cell TME audit (`https://github.com/birnayt/mc38-scrna-io-audit`). Two empirical observations from streaming 10x cDNA (`R2`) reads (~140 MB compressed per run, ~1 to 3M reads) might be useful for `mc38id` users working with single-cell datasets:

1. **Why default bulk cutoffs under-call 10x 3' scRNA-seq:** Because 10x 3' reads concentrate near the poly(A) tail and in vivo tumors are diluted by host C57BL/6 immune cells, very few internal coding SNV sites reach `MIN_DEPTH = 8` (`ref + alt >= 8`) with `>= 10` evaluable sites. Across our 18 callable discovery 10x cohorts, default `mc38id` returned `insufficient_coverage` on 16 of 18 (88.9%); in a separate held-out set of 7 callable unseen 10x cohorts, it returned `insufficient_coverage` on 6 of 7 (85.7%).
2. **Low-depth Fisher exact rule on the exact same v3 panel:** Using the same `kcount` output without changing any k-mers, simply testing `alt >= 1` among all covered sites (`ref + alt >= 1`) per lineage (`A_T`, `Bp + BM`, `C`, `Q`, `CT26`, `Mp + BM`) against all non-overlapping background panels via a one-sided Fisher exact test (`p < 1e-4` and `>= 5` detected foreground sites, plus checking `Bp > 0` and background-level `Mp` to separate `MC38-B` from `MCA205`) generalizes cleanly without retuning:
   - **Discovery (40 cohorts):** recovered 18 of 18 callable 10x libraries (9 `MC38-B`, 7 `MC38-A`, 2 `MC38-C`, `p = 2.2e-5` to `8.0e-91`), including FACS-sorted `CD45+` immune libraries down to 0.15% to 5.2% malignant cell carryover.
   - **Independent frozen validation (29 new runs, zero recalibration):**
     - Biological replicates: **9/9 (100%)** exact lineage concordance (`3 MC38-A`, `4 MC38-B`, `2 MC38-C`), while bulk thresholds missed 4/9.
     - Non-MC38 specificity controls: **6/6 (100%)** specificity (`0/6` false-positive MC38 calls on `CT26`, `LLC`, `B78`, draining lymph node, and spleen), and **2/2** `CT26` recovery including `CD45+`-sorted 10x `CT26` (`SRR40795064`, `24/102` sites, `p = 1.3e-18`, where bulk `mc38id` returned `insufficient_coverage`).
     - Unseen MC38 cohorts: **7/7** callable cohorts recovered (`4 MC38-A`, `3 MC38-B`, `p <= 9.2e-12`).

If you think an optional `--10x` (or `--low-depth`) flag in `mc38id.py` would be helpful alongside the existing bulk decision rule (keeping the default bulk behavior completely unchanged and warning users that low-depth calls should still check `Bp` vs `Mp` and non-overlapping background error rates), I would be happy to submit a minimal, pure-stdlib PR with unit tests.

Full validation table (`heldout_29_classifier_validation.csv`) and single-cell TME audit: `https://github.com/birnayt/mc38-scrna-io-audit`

Best,
Lucas Farias Rodrigues (`birnayt`)
