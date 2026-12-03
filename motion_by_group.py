#!/usr/bin/env python3
"""Read-only motion QC by group. Motion and censoring are identical across XCP-D runs, so the 36P 0.20 run is used.
Group labels are used only to check whether motion differs between groups (confounding check)."""
import csv
from collections import defaultdict
import numpy as np
from scipy import stats
rows = [r for r in csv.DictReader(open("subject_run_motion_censoring.tsv"), delimiter="\t") if r["run"] == "xcpd_36P_mincov0p20"]
sets = {r["subject"]: r for r in csv.DictReader(open("final_analysis_sets.tsv"), delimiter="\t")}
metrics = [("mean_FD", "mean_FD"), ("pct_censored", "pct_censored"), ("retained_seconds", "retained_seconds")]
def holm(pvals):
    order = sorted(range(len(pvals)), key=lambda i: pvals[i]); m = len(pvals); adj = [0]*m; run = 0
    for rank, i in enumerate(order):
        run = max(run, (m - rank) * pvals[i]); adj[i] = min(1.0, run)
    return adj
out_lines = []
for label, filt in [("ALL 90", lambda s: True), ("PRIMARY N=79", lambda s: sets[s]["PRIMARY_included"] == "yes"),
                    ("SENSITIVITY N=77", lambda s: sets[s]["SENS_excl_3895_3963_included"] == "yes")]:
    sub = [r for r in rows if filt(r["subject"])]
    print("== %s (n=%d)" % (label, len(sub)))
    for col, name in metrics:
        g = defaultdict(list)
        for r in sub:
            g[r["group"]].append(float(r[col]))
        desc = "; ".join("%s median %.3f (IQR %.3f–%.3f) n=%d" % (k, np.median(v), np.percentile(v, 25), np.percentile(v, 75), len(v)) for k, v in sorted(g.items()))
        H, p = stats.kruskal(*g.values())
        pairs = [("MC", "EB"), ("MC", "LB"), ("EB", "LB")]
        pv = [stats.mannwhitneyu(g[a], g[b], alternative="two-sided").pvalue for a, b in pairs]
        adj = holm(pv)
        print("  %s: %s | Kruskal-Wallis p=%.3f" % (name, desc, p))
        print("     pairwise Holm-adjusted: " + ", ".join("%s-%s p=%.3f" % (a, b, q) for (a, b), q in zip(pairs, adj)))
        out_lines.append([label, name, "; ".join("%s median=%.3f n=%d" % (k, np.median(v), len(v)) for k, v in sorted(g.items())),
                          "%.4f" % p, "; ".join("%s-%s=%.4f" % (a, b, q) for (a, b), q in zip(pairs, adj))])
with open("motion_by_group.tsv", "w", newline="") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["set", "metric", "group_summary", "kruskal_wallis_p", "pairwise_holm_p"])
    w.writerows(out_lines)
