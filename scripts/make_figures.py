#!/usr/bin/env python3
"""
Generate three publication-grade figures for the MC38 single-cell immunotherapy
and tumor microenvironment lineage audit (Okabe-Ito palette, zero forbidden dashes).
"""
import json
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from scipy.stats import mannwhitneyu, pearsonr, spearmanr

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(REPO, "data")
FIGS = os.path.join(REPO, "figures")
os.makedirs(FIGS, exist_ok=True)

# Okabe-Ito colorblind-safe palette
COL = {
    "MC38-A": "#0072B2",      # deep blue
    "MC38-B": "#D55E00",      # vermilion
    "MC38-C": "#009E73",      # bluish green
    "host":   "#8C8C8C",      # neutral gray
    "err":    "#C8C8C8",      # light gray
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
de_mal = pd.read_csv(os.path.join(DATA, "de_study_level_malignant_cycling.csv")).set_index("gene")
de_tam = pd.read_csv(os.path.join(DATA, "de_study_level_host_tam_mono.csv")).set_index("gene")


# =============================================================================
# FIGURE 1: 40-Cohort 10x Genotyping Census & Bulk-Rule Recovery Gap
# =============================================================================
def make_fig1():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.2, 5.4), gridspec_kw={"width_ratios": [1.05, 1.25]})
    fig.subplots_adjust(left=0.07, right=0.97, top=0.82, bottom=0.14, wspace=0.28)
    fig.suptitle(
        "MC38 Lineage Census Across 40 Public 10x scRNA-seq Cohorts (2022 to 2026)",
        fontsize=13.5, fontweight="bold", y=0.96, color=COL["dark"],
    )
    fig.text(
        0.5, 0.905,
        "Low-depth 10x Fisher genotyping over mc38id v3 k-mers recovers 18/18 callable cohorts vs 2/18 under bulk thresholds",
        ha="center", fontsize=9.8, color="#4B5563",
    )

    # Panel A: Grouped bar comparing Bulk mc38id rule vs 10x Fisher rule across lineages
    cats = ["MC38-A\n(Ptpn11 G503V)", "MC38-B\n(Kras G12C)", "MC38-C\n(Kras G13R)", "Low-tumor /\nHost-only", "Stream\nerror"]
    bulk_vals = [0, 1, 1, 34, 4]   # official mc38id: GSE186753=MC38-C, GSE284681=B/MCA205-shared, 34 insufficient_coverage, 4 err
    tenx_vals = [7, 9, 2, 18, 4]   # 10x Fisher: 7 MC38-A, 9 MC38-B, 2 MC38-C, 18 low-tumor/host, 4 err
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

    # Panel B: -log10(Fisher p) vs empirical % malignant cells across all 18 harmonized cohorts
    # Merge census Fisher p with mean empirical frac_malignant per GSE (baseline + GSE314521)
    mal_by_gse = samp.groupby(["gse", "lineage", "empirical_stratum"], as_index=False)[["frac_malignant", "n_qc_cells"]].mean()
    # Keep 1 row per GSE (GSE228560 has both arms same stratum)
    mal_by_gse = mal_by_gse.groupby(["gse", "lineage"], as_index=False).agg(
        frac_malignant=("frac_malignant", "mean"),
        empirical_stratum=("empirical_stratum", "first"),
    )
    m = mal_by_gse.merge(cen[["gse", "fisher_p", "declared_sort", "official_mc38id_verdict"]], on="gse", how="left")
    m["neglogp"] = -np.log10(np.clip(m["fisher_p"].fillna(1.0), 1e-95, 1.0))
    m["mal_pct"] = m["frac_malignant"] * 100.0

    ax2.axhline(4.0, color="#6B7280", linestyle="--", linewidth=1.0, alpha=0.8)
    ax2.text(78, 4.9, "Call threshold (p = 1e-4)", fontsize=8.2, color="#4B5563", ha="right")

    for _, row in m.iterrows():
        c = COL[row["lineage"]]
        is_cd45 = row["empirical_stratum"] == "cd45_sorted"
        marker = "s" if is_cd45 else "o"
        fc = "white" if is_cd45 else c
        ax2.scatter(row["mal_pct"], row["neglogp"], s=78, marker=marker, facecolor=fc, edgecolor=c, linewidth=1.8, zorder=4)

    # Selected non-overlapping callouts in exact data coordinates (zero overlap!)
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
            txt = label_text.get(gse, gse)
            ax2.annotate(
                txt,
                xy=(row["mal_pct"], row["neglogp"]),
                xytext=(tx, ty),
                textcoords="data",
                fontsize=7.6,
                color="#1F2937",
                ha=ha,
                va="center",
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
# FIGURE 2: Study-Level Malignant Cell Identity & Host TAM Polarization
# =============================================================================
def make_fig2():
    fig, axes = plt.subplots(2, 4, figsize=(14.2, 7.6))
    fig.subplots_adjust(left=0.06, right=0.98, top=0.83, bottom=0.11, hspace=0.44, wspace=0.30)
    fig.suptitle(
        "MC38-A vs MC38-B vs MC38-C: Study-Level Malignant Programs and Host Macrophage Polarization",
        fontsize=13.5, fontweight="bold", y=0.96, color=COL["dark"],
    )
    fig.text(
        0.5, 0.91,
        "Each point is one independent GEO study (zero cell-level pseudoreplication; 17 baseline studies, 343,679 QC cells across 29 GSMs)",
        ha="center", fontsize=9.8, color="#4B5563",
    )

    lineages = ["MC38-A", "MC38-B", "MC38-C"]
    x_pos = {"MC38-A": 0, "MC38-B": 1, "MC38-C": 2}
    rng = np.random.default_rng(42)

    # Row 1: Pure cycling malignant cells (Mki67+/Top2a+/Birc5+ Ptprc-)
    row1_specs = [
        ("malCyc_gene_Mmp2",   "Mmp2 (Sarcoma ECM)",     "Mmp2"),
        ("malCyc_gene_Isg15",  "Isg15 (Viral Mimicry)",  "Isg15"),
        ("malCyc_gene_Ifit1",  "Ifit1 (Type-I IFN)",     "Ifit1"),
        ("malCyc_gene_Krt8",   "Krt8 (Epithelial Keratin)", "Krt8"),
    ]
    # Row 2: Genetically identical C57BL/6 host macrophages (TAM_Mono)
    row2_specs = [
        ("tam_gene_Arg1",      "Arg1 (M2 Arginase-1)",   "Arg1"),
        ("tam_gene_Spp1",      "Spp1 (Osteopontin TAM)", "Spp1"),
        ("tam_gene_Fn1",       "Fn1 (Profibrotic TAM)",  "Fn1"),
        ("tam_gene_Cxcl10",    "Cxcl10 (IFN Chemokine)", "Cxcl10"),
    ]

    # Also grab held-out GSE314521 (MC38-A anti-PD-1) means to plot as gold star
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
                    ax.scatter(
                        xp + jit[j], srow[col_name],
                        s=56, marker="s" if is_cd45 else "o",
                        facecolor="white" if is_cd45 else COL[lin],
                        edgecolor=COL[lin], linewidth=1.6, zorder=4,
                    )
            # Plot held-out GSE314521 MC38-A anti-PD-1 as diamond
            if col_name in ho and not np.isnan(ho[col_name]):
                ax.scatter(0.22, ho[col_name], s=62, marker="D", facecolor="#F0E442", edgecolor="#111827", linewidth=1.0, zorder=5)

            # Annotate exact BH-FDR & Cliff's delta (MC38-A vs MC38-B)
            if gname == "Krt8":
                stat_txt = "MC38-C unique: 0.17 to 0.39\nMC38-A/B: <=0.004 (near zero)"
                ax.text(0.5, 0.96, stat_txt, transform=ax.transAxes, ha="center", va="top",
                        fontsize=7.7, color="#1F2937",
                        bbox=dict(boxstyle="round,pad=0.25", facecolor="#F9FAFB", edgecolor="#D1D5DB", lw=0.7))
            elif gname in de_tbl.index:
                p_val = de_tbl.loc[gname, "p"]
                fdr_val = de_tbl.loc[gname, "fdr"]
                cd_val = de_tbl.loc[gname, "cliffs_d"]
                stat_txt = f"A vs B: p={p_val:.4f}, FDR={fdr_val:.3f}\nCliff's d={cd_val:+.2f}"
                ax.text(0.5, 0.96, stat_txt, transform=ax.transAxes, ha="center", va="top",
                        fontsize=7.7, color="#1F2937",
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
        Line2D([0], [0], marker="D", color="w", markerfacecolor="#F0E442", markeredgecolor="#111827", markersize=6.5, label="Held-out MC38-A anti-PD-1 (GSE314521)"),
        Line2D([0], [0], color="#111827", lw=2.2, label="Study median"),
    ]
    fig.legend(handles=handles, loc="lower center", ncol=4, frameon=False, fontsize=8.8, bbox_to_anchor=(0.5, 0.01))

    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(FIGS, f"fig2_malignant_and_tam_polarization.{ext}"), dpi=300)
    plt.close(fig)


# =============================================================================
# FIGURE 3: Cross-Compartment IFN Coupling & Anti-Spillover / Sorting Controls
# =============================================================================
def make_fig3():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 5.5), gridspec_kw={"width_ratios": [1.12, 1.18]})
    fig.subplots_adjust(left=0.07, right=0.97, top=0.83, bottom=0.16, wspace=0.28)
    fig.suptitle(
        "Cross-Compartment IFN/ISG Coupling and Confounding Audit Across 16 Independent Studies",
        fontsize=13.5, fontweight="bold", y=0.96, color=COL["dark"],
    )
    fig.text(
        0.5, 0.905,
        "Tumor-intrinsic IFN tone tightly predicts host macrophage IFN state (r = 0.907), while Spp1 and Fn1 invert sign across compartments",
        ha="center", fontsize=9.8, color="#4B5563",
    )

    # Panel A: Malignant IFN/ISG vs Host TAM IFN/ISG scatter
    g16 = gse_df.dropna(subset=["malCyc_mod_IFN_ISG_ViralMimicry", "tam_mod_IFN_ISG_ViralMimicry"]).copy()
    xv = g16["malCyc_mod_IFN_ISG_ViralMimicry"].values
    yv = g16["tam_mod_IFN_ISG_ViralMimicry"].values
    r_p, p_p = pearsonr(xv, yv)
    r_s, p_s = spearmanr(xv, yv)

    # Fit OLS regression line
    slope, intercept = np.polyfit(xv, yv, 1)
    xs = np.linspace(0.05, 0.86, 100)
    ax1.plot(xs, slope * xs + intercept, color="#6B7280", linestyle="--", linewidth=1.3, zorder=2)

    for _, row in g16.iterrows():
        c = COL[row["lineage"]]
        is_cd45 = row["empirical_stratum"] == "cd45_sorted"
        ax1.scatter(
            row["malCyc_mod_IFN_ISG_ViralMimicry"],
            row["tam_mod_IFN_ISG_ViralMimicry"],
            s=82, marker="s" if is_cd45 else "o",
            facecolor="white" if is_cd45 else c,
            edgecolor=c, linewidth=1.8, zorder=4,
        )

    # Clean non-overlapping study labels
    offsets = {
        "GSE298274": (-8, -10, "right"),
        "GSE238084": (8, -6, "left"),
        "GSE246923": (8, 5, "left"),
        "GSE348233": (-8, 5, "right"),
        "GSE335282": (-8, 6, "right"),
        "GSE289532": (10, -14, "left"),
        "GSE186753": (8, -4, "left"),
        "GSE299896": (6, -13, "left"),
        "GSE349032": (-6, 12, "right"),
        "GSE222002": (-8, 7, "right"),
        "GSE282507": (-8, -5, "right"),
    }
    for _, row in g16.iterrows():
        g = row["gse"]
        if g in offsets:
            dx, dy, ha = offsets[g]
            ax1.annotate(
                g,
                (row["malCyc_mod_IFN_ISG_ViralMimicry"], row["tam_mod_IFN_ISG_ViralMimicry"]),
                xytext=(dx, dy), textcoords="offset points", fontsize=7.6, color="#1F2937", ha=ha,
                arrowprops=dict(arrowstyle="-", color="#9CA3AF", lw=0.6) if abs(dx) >= 8 or abs(dy) >= 10 else None,
            )

    ax1.text(
        0.04, 0.95,
        f"N = 16 independent studies\nPearson r = {r_p:.3f} (p = {p_p:.2e})\nSpearman rho = {r_s:.3f} (p = {p_s:.2e})",
        transform=ax1.transAxes, ha="left", va="top", fontsize=8.5,
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#F9FAFB", edgecolor="#D1D5DB", lw=0.8),
    )
    ax1.set_xlabel("Pure cycling malignant IFN / ISG module (log1p CP10K)", fontsize=9.8, fontweight="bold")
    ax1.set_ylabel("Host C57BL/6 TAM IFN / ISG module (log1p CP10K)", fontsize=9.8, fontweight="bold")
    ax1.set_xlim(0.03, 0.89)
    ax1.set_ylim(0.10, 1.24)
    ax1.set_title("A. Malignant vs Host Macrophage IFN/ISG Coupling", fontsize=10.8, fontweight="bold", loc="left", pad=10)
    ax1.grid(True, linestyle=":", alpha=0.35)

    # Panel B: Opposite-sign anti-spillover proof (MC38-B minus MC38-A in Malignant vs Host TAM)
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

    # Subtle highlight box around Spp1 & Fn1 showing opposite-sign anti-spillover proof
    ax2.axhspan(-0.5, 1.5, color="#FEF3C7", alpha=0.45, zorder=0)
    ax2.text(-1.26, 0.5, "Opposite sign\n(rules out tumor\nambient spillover)", fontsize=7.8, color="#92400E",
             ha="left", va="center", fontweight="bold")

    ax2.set_yticks(y)
    ax2.set_yticklabels(genes_b, fontsize=9.5, fontweight="bold")
    ax2.set_xlabel("Study-level mean difference: MC38-B minus MC38-A (log1p CP10K)", fontsize=9.6, fontweight="bold")
    ax2.set_xlim(-1.32, 1.48)
    ax2.set_ylim(-0.65, 6.45)
    ax2.set_title("B. Compartment Specificity & Ambient-RNA Audit", fontsize=10.8, fontweight="bold", loc="left", pad=10)
    ax2.legend(frameon=True, facecolor="white", edgecolor="#E5E7EB", fontsize=8.0, loc="upper left")
    ax2.grid(axis="x", linestyle=":", alpha=0.35)

    handles = [
        Line2D([0], [0], marker="o", color="w", markerfacecolor=COL["MC38-A"], markeredgecolor=COL["MC38-A"], markersize=7, label="MC38-A"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor=COL["MC38-B"], markeredgecolor=COL["MC38-B"], markersize=7, label="MC38-B"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor=COL["MC38-C"], markeredgecolor=COL["MC38-C"], markersize=7, label="MC38-C"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor="#4B5563", markeredgecolor="#4B5563", markersize=7, label="Whole tumor"),
        Line2D([0], [0], marker="s", color="w", markerfacecolor="white", markeredgecolor="#4B5563", markeredgewidth=1.6, markersize=7, label="CD45+ sorted"),
    ]
    fig.legend(handles=handles, loc="lower center", ncol=5, frameon=False, fontsize=8.6, bbox_to_anchor=(0.29, 0.01))

    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(FIGS, f"fig3_cross_compartment_coupling_and_controls.{ext}"), dpi=300)
    plt.close(fig)


if __name__ == "__main__":
    make_fig1()
    make_fig2()
    make_fig3()
    print("Generated all 3 figures (PNG + PDF) in", FIGS)
