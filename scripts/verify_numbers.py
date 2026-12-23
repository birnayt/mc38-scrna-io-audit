#!/usr/bin/env python3
"""
Programmatic verification of all v1.1.0 discovery, frozen held-out validation,
combined 24-study numbers, figure files, social card, and typography.
"""
import json
import os
import sys
import pandas as pd

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(REPO, "data")
errors = []

def check(cond, msg):
    if not cond:
        errors.append(msg)
        print(f"[FAIL] {msg}")
    else:
        print(f"[OK]   {msg}")

summary = json.load(open(os.path.join(DATA, "audit_summary.json")))
cen = pd.read_csv(os.path.join(DATA, "census_40_cohorts.csv"))
hval = pd.read_csv(os.path.join(DATA, "heldout_29_classifier_validation.csv"))
samp_all = pd.read_csv(os.path.join(DATA, "harmonized_37_samples_all.csv"))
base_all = pd.read_csv(os.path.join(DATA, "baseline_23_studies_combined.csv"))
de_mal = pd.read_csv(os.path.join(DATA, "de_study_level_malignant_cycling.csv")).set_index("gene")
de_tam = pd.read_csv(os.path.join(DATA, "de_study_level_host_tam_mono.csv")).set_index("gene")

# 1. Discovery + Held-out classifier checks
check(len(cen) == 40, f"Discovery census == 40 (got {len(cen)})")
check(summary["census_called_10x_total"] == 18, "Discovery 10x called == 18")
check(summary["census_called_official_bulk_mc38id"] == 2, "Discovery bulk called == 2")
check(len(hval) == 29, f"Held-out validation runs == 29 (got {len(hval)})")
hv = summary["heldout_validation"]
check(hv["armA_called_10x"] == 7 and hv["armA_called_bulk_mc38id"] == 1, "Arm A: 7/7 10x vs 1/7 bulk")
check(hv["armB_replicates_concordant_10x"] == 9 and hv["armB_replicates_total"] == 9, "Arm B: 9/9 biological replicate concordance")
check(hv["armC_false_positive_mc38"] == 0 and hv["armC_ct26_correctly_called"] == 2, "Arm C: 0/6 MC38 FP, 2/2 CT26")

# 2. Combined 24-study harmonization checks
check(len(samp_all) == 37, f"Combined GSMs == 37 (got {len(samp_all)})")
check(samp_all["gse"].nunique() == 24, f"Combined GSEs == 24 (got {samp_all['gse'].nunique()})")
check(len(base_all) == 23, f"Combined baseline GSEs == 23 (got {len(base_all)})")
check(int(samp_all["n_qc_cells"].sum()) == 410616, f"Total QC cells == 410,616 (got {int(samp_all['n_qc_cells'].sum())})")

# 3. Combined AUROC & coupling checks
comb = {x["feature"]: x for x in summary["combined_24_studies"]["key_combined_stats"]}
check(comb["tam_gene_Arg1"]["auroc"] == 1.0 and comb["tam_gene_Arg1"]["mwu_p"] < 2e-4, "Combined TAM Arg1 AUROC=1.000, p<2e-4")
check(comb["tam_gene_Vim"]["auroc"] == 1.0 and comb["tam_gene_Vim"]["mwu_p"] < 2e-4, "Combined TAM Vim AUROC=1.000, p<2e-4")
check(comb["malCyc_gene_Mmp2"]["auroc"] == 1.0 and comb["malCyc_gene_Mmp2"]["mwu_p"] < 2e-4, "Combined Mal Mmp2 AUROC=1.000, p<2e-4")
check(comb["tam_gene_Spp1"]["auroc"] > 0.96, "Combined TAM Spp1 AUROC>0.96")
check(comb["tam_gene_Fn1"]["auroc"] > 0.97, "Combined TAM Fn1 AUROC>0.97")
check(de_mal.loc["Spp1", "diff_B_minus_A"] < 0 and de_tam.loc["Spp1", "diff_B_minus_A"] > 0.9, "Spp1 opposite sign across compartments")
check(abs(summary["combined_24_studies"]["coupling_mal_tam_ifn_22"]["spearman_rho"] - 0.904) < 0.002, "22-study IFN Spearman rho == 0.904")

# 4. Figure + social card existence
for rel in [
    "figures/fig1_census_and_10x_calibration.png", "figures/fig1_census_and_10x_calibration.pdf",
    "figures/fig2_malignant_and_tam_polarization.png", "figures/fig2_malignant_and_tam_polarization.pdf",
    "figures/fig3_cross_compartment_coupling_and_controls.png", "figures/fig3_cross_compartment_coupling_and_controls.pdf",
    "figures/fig4_heldout_validation.png", "figures/fig4_heldout_validation.pdf",
    "launch_kit/social_card_16x9.png",
]:
    p = os.path.join(REPO, rel)
    check(os.path.exists(p) and os.path.getsize(p) > 10000, f"Asset exists: {rel}")

# 5. Typography check: zero forbidden dashes in all public docs & launch kit
forbidden = ["--", "\u2014", "\u2013"]
for rel in ["MANUSCRIPT.md", "README.md", "CITATION.cff", "SUBMISSION_GUIDE.md",
            "launch_kit/MC38ID_ISSUE_DRAFT.md", "launch_kit/POSTS_READY.md"]:
    txt = open(os.path.join(REPO, rel), encoding="utf-8").read()
    # Allow CLI flag `--10x` / `--low-depth` only inside inline backticks in MC38ID_ISSUE_DRAFT.md
    if rel == "launch_kit/MC38ID_ISSUE_DRAFT.md":
        import re
        txt_clean = re.sub(r"`[^`]+`", "", txt)
    else:
        txt_clean = txt
    bad = [f for f in forbidden if f in txt_clean]
    check(len(bad) == 0, f"Zero forbidden dashes in {rel} (found={bad})")

print(f"\nSUMMARY: {len(errors)} errors")
sys.exit(1 if errors else 0)
