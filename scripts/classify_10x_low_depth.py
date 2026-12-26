#!/usr/bin/env python3
"""
Standalone frozen low-depth 10x scRNA-seq lineage classifier for mc38id v3 k-mer counts.

This script reproduces the exact low-depth Fisher exact rule used in
birnayt/mc38-scrna-io-audit (v1.1.0) over the unmodified gustavolac/mc38id v3 panel
(sites.tsv and kmers.tsv). It requires only kcount output files (kmer <TAB> count)
and the mc38id panel directory.

Decision rule (frozen before held-out validation):
  - covered site  : ref + alt k-mer count >= 1
  - detected site : alt k-mer count >= 1
  - foreground sets vs all non-overlapping background sets (one-sided Fisher exact test):
      MC38-A : A_T       vs {Bp, BM, C, Q, CT26, Mp}
      MC38-B : Bp + BM   vs {A_T, C, Q, CT26, Mp}
      MC38-C : C         vs {A_T, Bp, BM, Q, CT26, Mp}
      MC38-D : Q         vs {A_T, Bp, BM, C, CT26, Mp}
      CT26   : CT26      vs {A_T, Bp, BM, C, Q, Mp}
      MCA205 : Mp + BM   vs {A_T, Bp, C, Q, CT26}
  - call threshold : best foreground p < 1e-4 and >= 5 detected foreground sites
                     (borderline if p < 1e-3 and >= 4; otherwise host_only_or_low_tumor).
  - For MC38-B vs MCA205 disambiguation, Bp and Mp counts are reported alongside the
    call so users can verify private Bp > 0 and background-level Mp (or vice versa).

Note: Upstream gustavolac/mc38id (commit f2fb1c7) now provides a built-in --low-depth
mode with stricter thresholds (p < 1e-6, >= 5x background fold, and >= 3 private
Bp/Mp sites at >= 2x ratio). See data/upstream_mc38id_f2fb1c7_comparison.csv for a
head-to-head comparison across 61 10x libraries.
"""
import argparse
import collections
import json
import os
import sys
from scipy.stats import fisher_exact


MAIN_CLASSES = [
    ("A_T",  "MC38-A"),
    ("Bp",   "MC38-B"),
    ("C",    "MC38-C"),
    ("Q",    "MC38-D"),
    ("CT26", "CT26"),
    ("X910", "4T1"),
    ("Mp",   "MCA205"),
    ("BM",   "B/MCA205"),
]

BG_SETS = {
    "MC38-A": (["A_T"],      ["Bp", "BM", "C", "Q", "CT26", "Mp"]),
    "MC38-B": (["Bp", "BM"], ["A_T", "C", "Q", "CT26", "Mp"]),
    "MC38-C": (["C"],        ["A_T", "Bp", "BM", "Q", "CT26", "Mp"]),
    "MC38-D": (["Q"],        ["A_T", "Bp", "BM", "C", "CT26", "Mp"]),
    "CT26":   (["CT26"],     ["A_T", "Bp", "BM", "C", "Q", "Mp"]),
    "MCA205": (["Mp", "BM"], ["A_T", "Bp", "C", "Q", "CT26"]),
}


class LightweightPanel:
    """Loads site classes and k-mer mappings from a gustavolac/mc38id panel directory."""

    def __init__(self, panel_dir):
        self.cls = {}
        with open(os.path.join(panel_dir, "sites.tsv"), encoding="utf-8") as fh:
            for line in fh:
                cols = line.rstrip("\n").split("\t")
                name, k = cols[4], cols[5]
                if k == "A":
                    if name.startswith("T:"):
                        k = "A_T"
                    elif name.startswith("x:K1L0M0"):
                        k = "A_K"
                    elif name.startswith("x:K0L1M0"):
                        k = "A_L"
                    else:
                        k = "A_other"
                self.cls[name] = k

        self.kmer = collections.defaultdict(list)
        with open(os.path.join(panel_dir, "kmers.tsv"), encoding="utf-8") as fh:
            for line in fh:
                kmer_seq, name, allele = line.rstrip("\n").split("\t")
                self.kmer[kmer_seq].append((name, allele))

    def sites_from_counts(self, counts_path):
        counts = collections.defaultdict(lambda: [0, 0])
        with open(counts_path, encoding="utf-8") as fh:
            for line in fh:
                cols = line.split()
                if len(cols) < 2:
                    continue
                c = int(cols[1])
                for name, allele in self.kmer.get(cols[0], ()):
                    counts[name][allele == "alt"] += c
        return counts


def read_sites_table(path):
    counts = {}
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            cols = line.rstrip("\n").split("\t")
            if len(cols) >= 3:
                counts[cols[0]] = [int(cols[1]), int(cols[2])]
    return counts


def classify_low_depth_10x(panel, site_counts, p_thresh=1e-4, min_sites=5):
    stats = {}
    for cls, lab in MAIN_CLASSES:
        ev1 = sum(1 for nm, (r, a) in site_counts.items() if panel.cls.get(nm) == cls and (r + a) >= 1)
        dt1 = sum(1 for nm, (r, a) in site_counts.items() if panel.cls.get(nm) == cls and (r + a) >= 1 and a >= 1)
        stats[cls] = {"label": lab, "ev1": ev1, "dt1": dt1}

    primary_tests = {}
    best_lab, best_p, best_dt1, best_ev1 = "unassigned", 1.0, 0, 0
    for lab, (fg_cls, bg_cls) in BG_SETS.items():
        fg_dt = sum(stats[c]["dt1"] for c in fg_cls)
        fg_ev = sum(stats[c]["ev1"] for c in fg_cls)
        bg_dt = sum(stats[c]["dt1"] for c in bg_cls)
        bg_ev = sum(stats[c]["ev1"] for c in bg_cls)
        if fg_ev > 0 and bg_ev > 0 and fg_dt >= 3:
            _, p = fisher_exact([[fg_dt, fg_ev - fg_dt], [bg_dt, bg_ev - bg_dt]], alternative="greater")
        else:
            p = 1.0
        primary_tests[lab] = {
            "fg_dt": fg_dt, "fg_ev": fg_ev,
            "bg_dt": bg_dt, "bg_ev": bg_ev,
            "fisher_p": float(p),
        }
        if p < best_p:
            best_lab, best_p, best_dt1, best_ev1 = lab, float(p), fg_dt, fg_ev

    if best_p < p_thresh and best_dt1 >= min_sites:
        call_10x = best_lab
    elif best_p < 1e-3 and best_dt1 >= 4:
        call_10x = f"{best_lab}(borderline)"
    else:
        call_10x = "host_only_or_low_tumor"

    return {
        "call_10x": call_10x,
        "best_lineage": best_lab,
        "sites_10x": f"{best_dt1}/{best_ev1}",
        "fisher_p": best_p,
        "A_dt1": f"{stats['A_T']['dt1']}/{stats['A_T']['ev1']}",
        "Bp_dt1": f"{stats['Bp']['dt1']}/{stats['Bp']['ev1']}",
        "BM_dt1": f"{stats['BM']['dt1']}/{stats['BM']['ev1']}",
        "Mp_dt1": f"{stats['Mp']['dt1']}/{stats['Mp']['ev1']}",
        "C_dt1": f"{stats['C']['dt1']}/{stats['C']['ev1']}",
        "Q_dt1": f"{stats['Q']['dt1']}/{stats['Q']['ev1']}",
        "CT26_dt1": f"{stats['CT26']['dt1']}/{stats['CT26']['ev1']}",
        "primary_tests": primary_tests,
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--panel", required=True, help="Path to gustavolac/mc38id panel directory (sites.tsv, kmers.tsv)")
    ap.add_argument("--sites", action="store_true", help="Inputs are per-site tables (name, ref, alt) instead of k-mer counts")
    ap.add_argument("--p-thresh", type=float, default=1e-4, help="One-sided Fisher exact p-value threshold (default: 1e-4)")
    ap.add_argument("--min-sites", type=int, default=5, help="Minimum detected foreground sites (default: 5)")
    ap.add_argument("--json", action="store_true", help="Output full results as JSON instead of TSV")
    ap.add_argument("files", nargs="+", help="kcount .counts.tsv files (or per-site TSVs with --sites)")
    args = ap.parse_args()

    panel = LightweightPanel(args.panel)
    results = []
    if not args.json:
        print("\t".join([
            "sample", "call_10x", "sites_10x", "fisher_p",
            "A_dt1", "Bp_dt1", "BM_dt1", "Mp_dt1", "C_dt1", "Q_dt1", "CT26_dt1",
        ]))

    for path in args.files:
        sample = os.path.basename(path).split(".")[0]
        counts = read_sites_table(path) if args.sites else panel.sites_from_counts(path)
        res = classify_low_depth_10x(panel, counts, p_thresh=args.p_thresh, min_sites=args.min_sites)
        res["sample"] = sample
        results.append(res)
        if not args.json:
            print("\t".join([
                sample, res["call_10x"], res["sites_10x"], f"{res['fisher_p']:.3e}",
                res["A_dt1"], res["Bp_dt1"], res["BM_dt1"], res["Mp_dt1"],
                res["C_dt1"], res["Q_dt1"], res["CT26_dt1"],
            ]))

    if args.json:
        json.dump(results, sys.stdout, indent=2)
        sys.stdout.write("\n")


if __name__ == "__main__":
    main()
