#!/usr/bin/env python3
"""
Generate four publication-grade figures (PNG + PDF) plus a 16:9 social card
for mc38-scrna-io-audit v1.1.0 (Okabe-Ito palette, zero forbidden dashes).
"""
import json
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from scipy.stats import pearsonr, spearmanr

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(REPO, "data")
FIGS = os.path.join(REPO, "figures")
KIT = os.path.join(REPO, "launch_kit")
os.makedirs(FIGS, exist_ok=True)
os.makedirs(KIT, exist_ok=True)

COL = {
    "MC38-A": "#0072B2",
    "MC38-B": "#D55E00",
    "MC38-C": "#009E73",
    "host":   "#8C8C8C",
    "err":    "#C8C8C8",
    "dark":   "#1F2937",
}

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.edgecolor": "#4B5563",
    "axes.linewidth": 0.9,
    "xtick.color": "#374151",
    "ytick.color": "#374151",
    "text.color": "#111827",
})

cen = pd.read_csv(os.path.join(DATA, "census_40_cohorts.csv"))
samp = pd.read_csv(os.path.join(DATA, "harmonized_29_samples.csv"))
gse_df = pd.read_csv(os.path.join(DATA, "baseline_17_studies.csv"))
gse_all = pd.read_csv(os.path.join(DATA, "baseline_23_studies_combined.csv"))
de_mal = pd.read_csv(os.path.join(DATA, "de_study_level_malignant_cycling.csv")).set_index("gene")
de_tam = pd.read_csv(os.path.join(DATA, "de_study_level_host_tam_mono.csv")).set_index("gene")


# =============================================================================
# FIGURE 1: Discovery 40-Cohort 10x Genotyping Census & Bulk-Rule Recovery Gap
# =============================================================================
def make_fig1():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.2, 5.4), gridspec_kw={"width_ratios": [1.05, 1.25]})
    fig.subplots_adjust(left=0.07, right=0.97, top=0.82, bottom=0.14, wspace=0.28)
    fig.suptitle(
        "MC38 Lineage Census Across 40 Discovery 10x scRNA-seq Cohorts (2022 to 2026)",
        fontsize=13.5, fontweight="bold", y=0.96, color=COL["dark"],
    )
    fig.text(
        0.5, 0.905,
        "Low-depth 10x Fisher genotyping over mc38id v3 k-mers recovers 18/18 callable cohorts vs 2/18 under bulk thresholds",
        ha="center", fontsize=9.8, color="#4B5563",
    )

    cats = ["MC38-A\n(Ptpn11 G503V)", "MC38-B\n(Kras G12C)", "MC38-C\n(Kras G13R)", "Low-tumor /\nHost-only", "Stream\nerror"]
    bulk_vals = [0, 1, 1, 34, 4]
    tenx_vals = [7, 9, 2, 18, 4]
    x = np.arange(len(cats))
    w = 0.36
    b1 = ax1.bar(x - w / 2, bulk_vals, width=w, color="#CBD5E1", edgecolor="#64748B", linewidth=0.9, label="Default mc38id bulk rule (d>=8, >=10 sites)")
    colors_10x = [COL["MC38-A"], COL["MC38-B"], COL["MC38-C"], COL["host"], COL["err"]]
    b2 = ax1.bar(x + w / 2, tenx_vals, width=w, color=colors_10x, edgecolor="#1F2937", linewidth=0.9, label="10x low-depth Fisher rule (d>=1, p<1e-4)")
    for bars in (b1, b2):
        for rect in bars:
            h = rect.get_height()
            ax1.text(rect.get_x() + rect.get_width() / 2, h + 0.6, f"{int(h)}", ha="center", va="bottom", fontsize=9, fontweight="bold")
    ax1.set_xticks(x)
    ax1.set_xticklabels(cats, fontsize=8.8)
    ax1.set_ylabel("Number of independent GEO cohorts", fontsize=10, fontweight="bold")
    ax1.set_ylim(0, 40)
    ax1.set_title("A. Cohort Recovery: Bulk Rule vs 10x Fisher Calibration", fontsize=10.8, fontweight="bold", loc="left", pad=10)
    ax1.legend(frameon=False, fontsize=8.4, loc="upper left")
    ax1.grid(axis="y", linestyle=":", alpha=0.4)

    mal_by_gse = samp.groupby(["gse", "lineage"], as_index=False).agg(
        frac_malignant=("frac_malignant", "mean"),
        empirical_stratum=("empirical_stratum", "first"),
    )
    m = mal_by_gse.merge(cen[["gse", "fisher_p", "declared_sort", "official_mc38id_verdict"]], on="gse", how="left")
    m["neglogp"] = -np.log10(np.clip(m["fisher_p"].fillna(1.0), 1e-95, 1.0))
    m["mal_pct"] = m["frac_malignant"] * 100.0

    ax2.axhline(4.0, color="#6B7280", linestyle="--", linewidth=1.0, alpha=0.8)
    ax2.text(80, 4.9, "Call threshold (p = 1e-4)", fontsize=8.2, color="#4B5563", ha="right")

    for _, row in m.iterrows():
        c = COL[row["lineage"]]
        is_cd45 = row["empirical_stratum"] == "cd45_sorted"
        ax2.scatter(row["mal_pct"], row["neglogp"], s=78, marker="s" if is_cd45 else "o",
                    facecolor="white" if is_cd45 else c, edgecolor=c, linewidth=1.8, zorder=4)

    callouts = {
        "GSE284681": (56.0, 88.5, "right"),
        "GSE220635": (64.0, 56.5, "right"),
        "GSE186753": (44.0, 52.0, "left"),
        "GSE264082": (29.0, 34.5, "left"),
        "GSE238084": (33.0, 26.0, "left"),
        "GSE349032": (48.0, 18.0, "left"),
        "GSE299896": (2.5,  50.0, "left"),
        "GSE228560": (12.0, 12.0, "left"),
        "GSE331406": (2.5,  37.0, "left"),
        "GSE282507": (10.0, -0.5, "left"),
    }
    label_text = {
        "GSE349032": "GSE349032 (labeled CD45+, 44.7% mal.)",
        "GSE282507": "GSE282507 (bulk-paired MC38-B)",
        "GSE331406": "GSE331406 (CD45+, 0.15% carryover)",
        "GSE299896": "GSE299896 (CD45+, 2.8% carryover)",
    }
    for _, row in m.iterrows():
        gse = row["gse"]
        if gse in callouts:
            tx, ty, ha = callouts[gse]
            ax2.annotate(
                label_text.get(gse, gse),
                xy=(row["mal_pct"], row["neglogp"]),
                xytext=(tx, ty), textcoords="data", fontsize=7.6, color="#1F2937",
                ha=ha, va="center",
                arrowprops=dict(arrowstyle="-", color="#9CA3AF", lw=0.7, shrinkA=1, shrinkB=4),
            )

    ax2.set_xlabel("Empirical malignant cell fraction in 10x matrix (%)", fontsize=10, fontweight="bold")
    ax2.set_ylabel("-log10(10x Fisher exact p-value)", fontsize=10, fontweight="bold")
    ax2.set_xlim(-3, 82)
    ax2.set_ylim(-4, 98)
    ax2.set_title("B. 10x Genotyping Signal vs Empirical Malignant Fraction", fontsize=10.8, fontweight="bold", loc="left", pad=10)
    ax2.grid(True, linestyle=":", alpha=0.35)

    handles = [
        Line2D([0], [0], marker="o", color="w", markerfacecolor=COL["MC38-A"], markeredgecolor=COL["MC38-A"], markersize=7, label="MC38-A (n=7)"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor=COL["MC38-B"], markeredgecolor=COL["MC38-B"], markersize=7, label="MC38-B (n=9)"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor=COL["MC38-C"], markeredgecolor=COL["MC38-C"], markersize=7, label="MC38-C (n=2)"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor="#4B5563", markeredgecolor="#4B5563", markersize=7, label="Filled: whole tumor"),
        Line2D([0], [0], marker="s", color="w", markerfacecolor="white", markeredgecolor="#4B5563", markeredgewidth=1.6, markersize=7, label="Open: CD45+ sorted"),
    ]
    ax2.legend(handles=handles, frameon=True, facecolor="white", edgecolor="#E5E7EB", fontsize=8.0, loc="upper left")

    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(FIGS, f"fig1_census_and_10x_calibration.{ext}"), dpi=300)
    plt.close(fig)


# =============================================================================
# FIGURE 2: Discovery Study-Level Malignant Programs & Host TAM Polarization
# =============================================================================
def make_fig2():
    fig, axes = plt.subplots(2, 4, figsize=(14.2, 7.6))
    fig.subplots_adjust(left=0.06, right=0.98, top=0.83, bottom=0.11, hspace=0.44, wspace=0.30)
    fig.suptitle(
        "MC38-A vs MC38-B vs MC38-C: Discovery Study-Level Malignant and Host TAM Associations",
        fontsize=13.5, fontweight="bold", y=0.96, color=COL["dark"],
    )
    fig.text(
        0.5, 0.91,
        "Each point is one independent GEO study (zero cell-level pseudoreplication; 17 discovery baseline studies, 343,679 QC cells)",
        ha="center", fontsize=9.8, color="#4B5563",
    )

    lineages = ["MC38-A", "MC38-B", "MC38-C"]
    x_pos = {"MC38-A": 0, "MC38-B": 1, "MC38-C": 2}
    rng = np.random.default_rng(42)

    row1_specs = [
        ("malCyc_gene_Mmp2",  "Mmp2 (Sarcoma ECM)",     "Mmp2"),
        ("malCyc_gene_Isg15", "Isg15 (Viral Mimicry)",  "Isg15"),
        ("malCyc_gene_Ifit1", "Ifit1 (Type-I IFN)",     "Ifit1"),
        ("malCyc_gene_Krt8",  "Krt8 (Epithelial Keratin)", "Krt8"),
    ]
    row2_specs = [
        ("tam_gene_Arg1",     "Arg1 (M2 Arginase-1)",   "Arg1"),
        ("tam_gene_Spp1",     "Spp1 (Osteopontin TAM)", "Spp1"),
        ("tam_gene_Fn1",      "Fn1 (Profibrotic TAM)",  "Fn1"),
        ("tam_gene_Cxcl10",   "Cxcl10 (IFN Chemokine)", "Cxcl10"),
    ]
    ho = samp[samp["gse"] == "GSE314521"].mean(numeric_only=True)

    for r_idx, (specs, de_tbl, row_label) in enumerate([
        (row1_specs, de_mal, "Pure Cycling Malignant Cells\n(mean log1p CP10K)"),
        (row2_specs, de_tam, "Host C57BL/6 Macrophages\n(mean log1p CP10K)"),
    ]):
        for c_idx, (col_name, title, gname) in enumerate(specs):
            ax = axes[r_idx, c_idx]
            sub = gse_df.dropna(subset=[col_name])
            ymax = max(sub[col_name].max(), ho.get(col_name, 0.0))
            for lin in lineages:
                dlin = sub[sub["lineage"] == lin]
                if len(dlin) == 0:
                    continue
                vals = dlin[col_name].values
                med = np.median(vals)
                xp = x_pos[lin]
                ax.plot([xp - 0.24, xp + 0.24], [med, med], color="#111827", linewidth=2.2, zorder=3)
                jit = rng.uniform(-0.12, 0.12, size=len(dlin))
                for j, (_, srow) in enumerate(dlin.iterrows()):
                    is_cd45 = srow["empirical_stratum"] == "cd45_sorted"
                    ax.scatter(xp + jit[j], srow[col_name], s=56, marker="s" if is_cd45 else "o",
                               facecolor="white" if is_cd45 else COL[lin], edgecolor=COL[lin], linewidth=1.6, zorder=4)
            if col_name in ho and not np.isnan(ho[col_name]):
                ax.scatter(0.22, ho[col_name], s=62, marker="D", facecolor="#F0E442", edgecolor="#111827", linewidth=1.0, zorder=5)

            if gname == "Krt8":
                stat_txt = "MC38-C unique: 0.17 to 0.39\nMC38-A/B: <=0.004 (near zero)"
            else:
                p_val = de_tbl.loc[gname, "p"]
                fdr_val = de_tbl.loc[gname, "fdr"]
                cd_val = de_tbl.loc[gname, "cliffs_d"]
                stat_txt = f"A vs B: p={p_val:.4f}, FDR={fdr_val:.3f}\nCliff's d={cd_val:+.2f}"
            ax.text(0.5, 0.96, stat_txt, transform=ax.transAxes, ha="center", va="top", fontsize=7.7, color="#1F2937",
                    bbox=dict(boxstyle="round,pad=0.25", facecolor="#F9FAFB", edgecolor="#D1D5DB", lw=0.7))

            ax.set_xticks([0, 1, 2])
            ax.set_xticklabels(["MC38-A", "MC38-B", "MC38-C"], fontsize=8.8, fontweight="bold")
            ax.set_xlim(-0.5, 2.5)
            ax.set_ylim(-0.04 * max(ymax, 0.2), max(ymax * 1.32, 0.25))
            ax.set_title(title, fontsize=10.0, fontweight="bold", pad=6)
            if c_idx == 0:
                ax.set_ylabel(row_label, fontsize=9.3, fontweight="bold")
            ax.grid(axis="y", linestyle=":", alpha=0.35)

    handles = [
        Line2D([0], [0], marker="o", color="w", markerfacecolor="#4B5563", markeredgecolor="#4B5563", markersize=7, label="Whole tumor study"),
        Line2D([0], [0], marker="s", color="w", markerfacecolor="white", markeredgecolor="#4B5563", markeredgewidth=1.6, markersize=7, label="CD45+ sorted study"),
        Line2D([0], [0], marker="D", color="w", markerfacecolor="#F0E442", markeredgecolor="#111827", markersize=6.5, label="Anti-PD-1 MC38-A check (GSE314521)"),
        Line2D([0], [0], color="#111827", lw=2.2, label="Study median"),
    ]
    fig.legend(handles=handles, loc="lower center", ncol=4, frameon=False, fontsize=8.8, bbox_to_anchor=(0.5, 0.01))

    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(FIGS, f"fig2_malignant_and_tam_polarization.{ext}"), dpi=300)
    plt.close(fig)


# =============================================================================
# FIGURE 3: Cross-Compartment IFN Coupling (22 Studies) & Anti-Spillover Audit
# =============================================================================
def make_fig3():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 5.5), gridspec_kw={"width_ratios": [1.12, 1.18]})
    fig.subplots_adjust(left=0.07, right=0.97, top=0.83, bottom=0.16, wspace=0.28)
    fig.suptitle(
        "Cross-Compartment IFN/ISG Coupling (22 Studies) and Ambient-RNA Audit",
        fontsize=13.5, fontweight="bold", y=0.96, color=COL["dark"],
    )
    fig.text(
        0.5, 0.905,
        "Malignant and host macrophage IFN/ISG tone co-vary strongly across 22 independent studies (rho = 0.904), while Spp1 and Fn1 invert sign",
        ha="center", fontsize=9.8, color="#4B5563",
    )

    g22 = gse_all.dropna(subset=["malCyc_mod_IFN_ISG_ViralMimicry", "tam_mod_IFN_ISG_ViralMimicry"]).copy()
    xv = g22["malCyc_mod_IFN_ISG_ViralMimicry"].values
    yv = g22["tam_mod_IFN_ISG_ViralMimicry"].values
    r_p, p_p = pearsonr(xv, yv)
    r_s, p_s = spearmanr(xv, yv)

    slope, intercept = np.polyfit(xv, yv, 1)
    xs = np.linspace(0.05, 0.92, 100)
    ax1.plot(xs, slope * xs + intercept, color="#6B7280", linestyle="--", linewidth=1.3, zorder=2)

    for _, row in g22.iterrows():
        c = COL[row["lineage"]]
        is_ho = row["cohort_split"] == "heldout"
        is_cd45 = row["empirical_stratum"] == "cd45_sorted"
        marker = "^" if is_ho else ("s" if is_cd45 else "o")
        fc = "white" if is_cd45 else c
        ax1.scatter(row["malCyc_mod_IFN_ISG_ViralMimicry"], row["tam_mod_IFN_ISG_ViralMimicry"],
                    s=84 if is_ho else 74, marker=marker, facecolor=fc, edgecolor=c, linewidth=1.8, zorder=4)

    ax1.text(
        0.04, 0.95,
        f"N = 22 studies (16 discovery + 6 held-out)\nPearson r = {r_p:.3f} (p = {p_p:.2e})\nSpearman rho = {r_s:.3f} (p = {p_s:.2e})",
        transform=ax1.transAxes, ha="left", va="top", fontsize=8.4,
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#F9FAFB", edgecolor="#D1D5DB", lw=0.8),
    )
    ax1.set_xlabel("Pure cycling malignant IFN / ISG module (log1p CP10K)", fontsize=9.8, fontweight="bold")
    ax1.set_ylabel("Host C57BL/6 TAM IFN / ISG module (log1p CP10K)", fontsize=9.8, fontweight="bold")
    ax1.set_xlim(0.03, 0.96)
    ax1.set_ylim(0.10, 1.32)
    ax1.set_title("A. Malignant vs Host Macrophage IFN/ISG Coupling", fontsize=10.8, fontweight="bold", loc="left", pad=10)
    ax1.grid(True, linestyle=":", alpha=0.35)

    genes_b = ["Spp1", "Fn1", "Arg1", "Cxcl10", "Isg15", "Mmp2"]
    mal_diff = [de_mal.loc[g, "diff_B_minus_A"] for g in genes_b]
    tam_diff = [de_tam.loc[g, "diff_B_minus_A"] for g in genes_b]
    y = np.arange(len(genes_b))
    h = 0.35
    ax2.axvline(0.0, color="#374151", linewidth=1.0)
    ax2.barh(y + h / 2, mal_diff, height=h, color="#0072B2", edgecolor="#1F2937", linewidth=0.8, label="Pure cycling malignant cells (B minus A)")
    ax2.barh(y - h / 2, tam_diff, height=h, color="#D55E00", edgecolor="#1F2937", linewidth=0.8, label="Host C57BL/6 TAMs (B minus A)")

    for i, (md, td) in enumerate(zip(mal_diff, tam_diff)):
        ax2.text(md + (0.04 if md >= 0 else -0.04), i + h / 2, f"{md:+.2f}",
                 va="center", ha="left" if md >= 0 else "right", fontsize=8.0, color="#0072B2", fontweight="bold")
        ax2.text(td + (0.04 if td >= 0 else -0.04), i - h / 2, f"{td:+.2f}",
                 va="center", ha="left" if td >= 0 else "right", fontsize=8.0, color="#D55E00", fontweight="bold")

    ax2.axhspan(-0.5, 1.5, color="#FEF3C7", alpha=0.45, zorder=0)
    ax2.text(-1.26, 0.5, "Opposite sign\n(rules out tumor\nambient spillover)", fontsize=7.8, color="#92400E",
             ha="left", va="center", fontweight="bold")

    ax2.set_yticks(y)
    ax2.set_yticklabels(genes_b, fontsize=9.5, fontweight="bold")
    ax2.set_xlabel("Discovery study-level mean difference: MC38-B minus MC38-A", fontsize=9.6, fontweight="bold")
    ax2.set_xlim(-1.32, 1.48)
    ax2.set_ylim(-0.65, 6.45)
    ax2.set_title("B. Compartment Specificity & Ambient-RNA Audit", fontsize=10.8, fontweight="bold", loc="left", pad=10)
    ax2.legend(frameon=True, facecolor="white", edgecolor="#E5E7EB", fontsize=8.0, loc="upper left")
    ax2.grid(axis="x", linestyle=":", alpha=0.35)

    handles = [
        Line2D([0], [0], marker="o", color="w", markerfacecolor=COL["MC38-A"], markeredgecolor=COL["MC38-A"], markersize=7, label="MC38-A"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor=COL["MC38-B"], markeredgecolor=COL["MC38-B"], markersize=7, label="MC38-B"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor=COL["MC38-C"], markeredgecolor=COL["MC38-C"], markersize=7, label="MC38-C"),
        Line2D([0], [0], marker="^", color="w", markerfacecolor="#4B5563", markeredgecolor="#4B5563", markersize=7, label="Triangle: held-out cohort"),
        Line2D([0], [0], marker="s", color="w", markerfacecolor="white", markeredgecolor="#4B5563", markeredgewidth=1.6, markersize=7, label="Open: CD45+ sorted"),
    ]
    fig.legend(handles=handles, loc="lower center", ncol=5, frameon=False, fontsize=8.4, bbox_to_anchor=(0.31, 0.01))

    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(FIGS, f"fig3_cross_compartment_coupling_and_controls.{ext}"), dpi=300)
    plt.close(fig)


# =============================================================================
# FIGURE 4: Independent Frozen Held-Out Validation (Classifier + Zero-Shot TME)
# =============================================================================
def make_fig4():
    fig = plt.figure(figsize=(14.0, 6.2))
    gs_l = fig.add_gridspec(1, 1, left=0.06, right=0.39, top=0.80, bottom=0.20)
    gs_r = fig.add_gridspec(2, 3, left=0.45, right=0.98, top=0.76, bottom=0.14, hspace=0.48, wspace=0.34)
    ax1 = fig.add_subplot(gs_l[0, 0])

    fig.suptitle(
        "Independent Out-of-Sample Validation (Zero Recalibration): Classifier and Zero-Shot TME Replication",
        fontsize=13.2, fontweight="bold", y=0.96, color=COL["dark"],
    )
    fig.text(
        0.5, 0.90,
        "Frozen 10x Fisher classifier across 29 new runs (Arms A, B, C) and zero-shot replication in 6 unseen MC38 studies (66,937 new QC cells)",
        ha="center", fontsize=9.6, color="#4B5563",
    )

    # Panel A: Frozen 10x vs Bulk mc38id across the 3 independent validation arms
    arms = [
        "Arm A: Unseen\nMC38 callable\n(n=7)",
        "Arm B: Bio\nreplicates\n(n=9)",
        "Arm C: Non-MC38\nneg. specificity\n(n=6)",
    ]
    bulk_pct = [100 * 1 / 7, 100 * 5 / 9, 100 * 6 / 6]   # Arm A 1/7, Arm B 5/9 (3 B/MCA205 + 2 C), Arm C 6/6 no MC38 FP
    tenx_pct = [100 * 7 / 7, 100 * 9 / 9, 100 * 6 / 6]   # Arm A 7/7, Arm B 9/9 exact, Arm C 6/6 (0 FP + 2/2 CT26)
    x = np.arange(len(arms))
    w = 0.34
    b1 = ax1.bar(x - w / 2, bulk_pct, width=w, color="#CBD5E1", edgecolor="#64748B", linewidth=0.9, label="Default bulk mc38id rule")
    b2 = ax1.bar(x + w / 2, tenx_pct, width=w, color="#009E73", edgecolor="#1F2937", linewidth=0.9, label="Frozen 10x Fisher rule (no retuning)")

    bulk_lbl = ["1/7\n(14%)", "5/9*\n(56%)", "6/6\n(100%)"]
    tenx_lbl = ["7/7\n(100%)", "9/9\n(100%)", "6/6\n(100%)"]
    for rect, lbl in zip(b1, bulk_lbl):
        ax1.text(rect.get_x() + rect.get_width() / 2, rect.get_height() + 2, lbl, ha="center", va="bottom", fontsize=8.0, color="#475569", fontweight="bold")
    for rect, lbl in zip(b2, tenx_lbl):
        ax1.text(rect.get_x() + rect.get_width() / 2, rect.get_height() + 2, lbl, ha="center", va="bottom", fontsize=8.2, color="#065F46", fontweight="bold")

    ax1.set_xticks(x)
    ax1.set_xticklabels(arms, fontsize=8.6)
    ax1.set_ylabel("Accuracy / Recovery / Specificity (%)", fontsize=9.8, fontweight="bold")
    ax1.set_ylim(0, 134)
    ax1.set_title("A. Frozen 10x Classifier Generalization (29 New Runs)", fontsize=10.3, fontweight="bold", loc="left", pad=10)
    ax1.legend(frameon=False, fontsize=8.0, loc="upper center", ncol=1)
    ax1.text(0.0, -0.22, "*Bulk rule gave B/MCA205-shared on 3/4 MC38-B replicates and missed 3/3 MC38-A.\nArm C: CT26 (2/2 called CT26 by 10x), LLC, B78, TDLN, Spleen (0/6 MC38 FP).",
             transform=ax1.transAxes, fontsize=7.2, color="#4B5563", va="top")
    ax1.grid(axis="y", linestyle=":", alpha=0.35)

    # Panel B: 6-panel zero-shot held-out replication vs discovery distribution
    ho_specs = [
        ("malCyc_gene_Mmp2",  "Malignant Mmp2",   "HO: 3/3 vs 3/3"),
        ("malCyc_gene_Isg15", "Malignant Isg15",  "HO: 3/3 vs 3/3"),
        ("malCyc_gene_Ifit1", "Malignant Ifit1",  "HO: 3/3 vs 3/3"),
        ("tam_gene_Arg1",     "Host TAM Arg1",    "HO: 3/3 vs 3/3"),
        ("tam_gene_Spp1",     "Host TAM Spp1",    "HO: 3/3 vs 3/3"),
        ("tam_gene_Fn1",      "Host TAM Fn1",     "HO: 3/3 vs 3/3"),
    ]
    disc = gse_all[gse_all["cohort_split"] == "discovery"]
    held = gse_all[gse_all["cohort_split"] == "heldout"]
    rng = np.random.default_rng(7)

    for idx, (col_name, ttl, badge) in enumerate(ho_specs):
        ax = fig.add_subplot(gs_r[idx // 3, idx % 3])
        ymax = max(gse_all[col_name].dropna().max(), 0.3)
        for xp, lin in [(0, "MC38-A"), (1, "MC38-B")]:
            d_vals = disc[disc["lineage"] == lin][col_name].dropna().values
            h_vals = held[held["lineage"] == lin][col_name].dropna().values
            # Discovery points faded gray-tinted circles on left, Held-out vivid triangles on right
            ax.scatter(xp - 0.16 + rng.uniform(-0.06, 0.06, len(d_vals)), d_vals,
                       s=34, marker="o", facecolor=COL[lin], edgecolor="none", alpha=0.35, zorder=2)
            ax.scatter(xp + 0.16 + rng.uniform(-0.05, 0.05, len(h_vals)), h_vals,
                       s=58, marker="^", facecolor=COL[lin], edgecolor="#111827", linewidth=0.9, zorder=4)
            ax.plot([xp + 0.03, xp + 0.29], [np.median(h_vals), np.median(h_vals)], color="#111827", lw=2.0, zorder=5)

        ax.text(0.5, 0.95, f"{badge} (AUROC=1.00)", transform=ax.transAxes, ha="center", va="top",
                fontsize=7.3, color="#065F46", fontweight="bold",
                bbox=dict(boxstyle="round,pad=0.2", facecolor="#ECFDF5", edgecolor="#A7F3D0", lw=0.7))
        ax.set_xticks([0, 1])
        ax.set_xticklabels(["MC38-A", "MC38-B"], fontsize=8.4, fontweight="bold")
        ax.set_xlim(-0.48, 1.48)
        ax.set_ylim(-0.04 * ymax, ymax * 1.30)
        ax.set_title(ttl, fontsize=9.2, fontweight="bold", pad=5)
        ax.grid(axis="y", linestyle=":", alpha=0.35)

    fig.text(0.45, 0.825, "B. Zero-Shot Replication in 6 Completely Unseen Studies (3 MC38-A vs 3 MC38-B)",
             fontsize=10.3, fontweight="bold", color="#111827")

    handles_b = [
        Line2D([0], [0], marker="o", color="w", markerfacecolor="#6B7280", alpha=0.45, markersize=7, label="Discovery studies (n=14 to 15)"),
        Line2D([0], [0], marker="^", color="w", markerfacecolor="#111827", markeredgecolor="#111827", markersize=7, label="Unseen held-out studies (3 MC38-A vs 3 MC38-B)"),
        Line2D([0], [0], color="#111827", lw=2.0, label="Held-out median"),
    ]
    fig.legend(handles=handles_b, loc="lower center", ncol=3, frameon=False, fontsize=8.4, bbox_to_anchor=(0.68, 0.02))

    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(FIGS, f"fig4_heldout_validation.{ext}"), dpi=300)
    plt.close(fig)


# =============================================================================
# 16:9 SOCIAL CARD (2400x1350) for X / Bluesky / Reddit
# =============================================================================
def make_social_card():
    fig = plt.figure(figsize=(16, 9), dpi=150)
    fig.patch.set_facecolor("#FFFFFF")

    # Top header banner
    ax_top = fig.add_axes([0.0, 0.81, 1.0, 0.19])
    ax_top.set_facecolor("#0F172A")
    ax_top.set_xticks([]); ax_top.set_yticks([])
    for s in ax_top.spines.values(): s.set_visible(False)
    ax_top.text(0.035, 0.64, "Hidden MC38 Tumor Lineages Associate With Divergent Host Macrophages & IFN Tone",
                color="#FFFFFF", fontsize=20, fontweight="bold", va="center")
    ax_top.text(0.035, 0.25, "54 public 10x scRNA-seq cohorts audited via mc38id v3  |  24 studies harmonized (410,616 QC cells)  |  zero cell-level pseudoreplication",
                color="#CBD5E1", fontsize=12.5, va="center")

    # Three clean panels in main body
    ax1 = fig.add_axes([0.055, 0.14, 0.265, 0.56])
    ax2 = fig.add_axes([0.385, 0.14, 0.265, 0.56])
    ax3 = fig.add_axes([0.715, 0.14, 0.255, 0.56])

    # Panel 1: Host TAM Arg1 across ALL 21 baseline MC38-A vs MC38-B studies (AUROC = 1.000!)
    rng = np.random.default_rng(11)
    for ax, col_name, title, ylab, stat in [
        (ax1, "tam_gene_Arg1", "Host C57BL/6 TAM Arg1", "Mean log1p CP10K (study level)", "21/21 zero overlap\nAUROC = 1.00, p = 1.4e-4"),
        (ax2, "tam_gene_Spp1", "Host C57BL/6 TAM Spp1", "Mean log1p CP10K (study level)", "2.4x higher in MC38-B\nAUROC = 0.96, p = 4.4e-4"),
        (ax3, "malCyc_gene_Mmp2", "Malignant Cycling Mmp2", "Mean log1p CP10K (study level)", "20/20 zero overlap\nAUROC = 1.00, p = 2.0e-4"),
    ]:
        sub = gse_all[gse_all["lineage"].isin(["MC38-A", "MC38-B"])].dropna(subset=[col_name])
        ymax = sub[col_name].max()
        for xp, lin in [(0, "MC38-A"), (1, "MC38-B")]:
            d = sub[sub["lineage"] == lin]
            med = d[col_name].median()
            ax.plot([xp - 0.25, xp + 0.25], [med, med], color="#111827", lw=2.8, zorder=3)
            for _, row in d.iterrows():
                is_ho = row["cohort_split"] == "heldout"
                ax.scatter(xp + rng.uniform(-0.14, 0.14), row[col_name],
                           s=95 if is_ho else 72, marker="^" if is_ho else "o",
                           facecolor=COL[lin], edgecolor="#111827" if is_ho else "white", linewidth=1.1, zorder=4)
        ax.text(0.5, 0.95, stat, transform=ax.transAxes, ha="center", va="top", fontsize=10.2, fontweight="bold",
                color="#0F172A", bbox=dict(boxstyle="round,pad=0.3", facecolor="#F8FAFC", edgecolor="#CBD5E1", lw=1.0))
        ax.set_xticks([0, 1])
        ax.set_xticklabels(["MC38-A\n(Ptpn11 G503V)", "MC38-B\n(Kras G12C)"], fontsize=11.0, fontweight="bold")
        ax.set_xlim(-0.5, 1.5)
        ax.set_ylim(-0.05 * ymax, ymax * 1.32)
        ax.set_title(title, fontsize=13.5, fontweight="bold", pad=10, color="#0F172A")
        ax.set_ylabel(ylab, fontsize=10.5, fontweight="bold")
        ax.grid(axis="y", linestyle=":", alpha=0.4)

    # Bottom footer strip
    fig.text(0.035, 0.035, "Circles: discovery (n=14 to 15)  |  Triangles: unseen held-out (3 vs 3)  |  Frozen classifier: 9/9 replicates, 6/6 neg controls",
             fontsize=10.2, color="#374151", fontweight="bold")
    fig.text(0.965, 0.035, "github.com/birnayt/mc38-scrna-io-audit", ha="right", fontsize=10.8, color="#0072B2", fontweight="bold")

    fig.savefig(os.path.join(KIT, "social_card_16x9.png"), dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    make_fig1()
    make_fig2()
    make_fig3()
    make_fig4()
    make_social_card()
    print("Generated Figures 1 to 4 (PNG + PDF) and 16:9 social card!")
