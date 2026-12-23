#!/usr/bin/env python3
"""
Programmatic verification of all headline numbers, study-level statistics,
file integrity, and typography (zero forbidden dashes) for mc38-scrna-io-audit.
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

# 1. Verify data summary JSON & CSV consistency
summary = json.load(open(os.path.join(DATA, "audit_summary.json")))
cen = pd.read_csv(os.path.join(DATA, "census_40_cohorts.csv"))
samp = pd.read_csv(os.path.join(DATA, "harmonized_29_samples.csv"))
base = pd.read_csv(os.path.join(DATA, "baseline_17_studies.csv"))
de_mal = pd.read_csv(os.path.join(DATA, "de_study_level_malignant_cycling.csv")).set_index("gene")
de_tam = pd.read_csv(os.path.join(DATA, "de_study_level_host_tam_mono.csv")).set_index("gene")

check(len(cen) == 40, f"Census rows == 40 (got {len(cen)})")
check(summary["census_called_10x_total"] == 18, f"10x Fisher called == 18 (got {summary['census_called_10x_total']})")
check(summary["census_called_official_bulk_mc38id"] == 2, f"Bulk mc38id called == 2 (got {summary['census_called_official_bulk_mc38id']})")
check(len(samp) == 29, f"Harmonized GSMs == 29 (got {len(samp)})")
check(samp["gse"].nunique() == 18, f"Harmonized GSEs == 18 (got {samp['gse'].nunique()})")
check(len(base) == 17, f"Baseline GSEs == 17 (got {len(base)})")
check(int(samp["n_qc_cells"].sum()) == 343679, f"Total QC cells == 343,679 (got {int(samp['n_qc_cells'].sum())})")
check(int(samp["n_malignant_cycling"].sum()) == 77357, f"Total cycling malignant == 77,357 (got {int(samp['n_malignant_cycling'].sum())})")

# 2. Verify key BH-FDR study-level discoveries
check(de_mal.loc["Mmp2", "cliffs_d"] == 1.0 and de_mal.loc["Mmp2", "fdr"] < 0.05, "Malignant Mmp2 Cliff's d=1.0, FDR<0.05")
check(de_mal.loc["Isg15", "cliffs_d"] < -0.95 and de_mal.loc["Isg15", "fdr"] < 0.05, "Malignant Isg15 Cliff's d<-0.95, FDR<0.05")
check(de_mal.loc["Ifit1", "cliffs_d"] < -0.95 and de_mal.loc["Ifit1", "fdr"] < 0.05, "Malignant Ifit1 Cliff's d<-0.95, FDR<0.05")
check(de_tam.loc["Arg1", "cliffs_d"] == 1.0 and de_tam.loc["Arg1", "fdr"] < 0.02, "Host TAM Arg1 Cliff's d=1.0, FDR<0.02")
check(de_tam.loc["Spp1", "cliffs_d"] > 0.92 and de_tam.loc["Spp1", "fdr"] < 0.03, "Host TAM Spp1 Cliff's d>0.92, FDR<0.03")
check(de_tam.loc["Fn1", "cliffs_d"] > 0.92 and de_tam.loc["Fn1", "fdr"] < 0.03, "Host TAM Fn1 Cliff's d>0.92, FDR<0.03")
check(de_tam.loc["Cxcl10", "cliffs_d"] < -0.95 and de_tam.loc["Cxcl10", "fdr"] < 0.025, "Host TAM Cxcl10 Cliff's d<-0.95, FDR<0.025")

# Opposite-sign anti-spillover proof
check(de_mal.loc["Spp1", "diff_B_minus_A"] < 0 and de_tam.loc["Spp1", "diff_B_minus_A"] > 0.9, "Spp1 opposite sign across compartments")
check(de_mal.loc["Fn1", "diff_B_minus_A"] < 0 and de_tam.loc["Fn1", "diff_B_minus_A"] > 1.0, "Fn1 opposite sign across compartments")

# Cross-compartment IFN coupling
check(abs(summary["coupling_mal_tam_ifn"]["pearson_r"] - 0.9067) < 0.002, "Malignant vs TAM IFN Pearson r == 0.907")
check(abs(summary["coupling_mal_tam_ifn"]["spearman_rho"] - 0.9118) < 0.002, "Malignant vs TAM IFN Spearman rho == 0.912")

# 3. Verify all figures exist
for fn in [
    "fig1_census_and_10x_calibration.png", "fig1_census_and_10x_calibration.pdf",
    "fig2_malignant_and_tam_polarization.png", "fig2_malignant_and_tam_polarization.pdf",
    "fig3_cross_compartment_coupling_and_controls.png", "fig3_cross_compartment_coupling_and_controls.pdf",
]:
    p = os.path.join(REPO, "figures", fn)
    check(os.path.exists(p) and os.path.getsize(p) > 10000, f"Figure exists: {fn}")

# 4. Typography check: zero forbidden dashes (--, em-dash, en-dash) in public docs & figure script
forbidden = ["--", "\u2014", "\u2013"]
for rel in ["MANUSCRIPT.md", "README.md", "CITATION.cff", "SUBMISSION_GUIDE.md"]:
    p = os.path.join(REPO, rel)
    if not os.path.exists(p):
        continue
    txt = open(p, encoding="utf-8").read()
    bad = [f for f in forbidden if f in txt]
    check(len(bad) == 0, f"Zero forbidden dashes in {rel} (found={bad})")

print(f"\nSUMMARY: {len(errors)} errors")
sys.exit(1 if errors else 0)
