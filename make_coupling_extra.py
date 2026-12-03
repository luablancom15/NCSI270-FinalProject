#!/usr/bin/env python3
"""(1) Histogram of the primary DMN–FPN coupling (mean Fisher z over 897 pairs), primary N = 79, both strategies,
with outliers flagged by the 1.5 x IQR rule. (2) Heatmaps of adjusted group differences per DMN–FPN connection,
taken from the edge-wise inferential analysis (bilinguals minus monolinguals; EB − LB). Dots mark uncorrected p < 0.05;
no connection survives FDR. Read-only on analysis outputs; writes only inside coupling_extra_figures/."""
import csv, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
ROOT = "/hickory/users/l/u/luabm/derivatives/roi_definition/coupling"
OUT = "/hickory/users/l/u/luabm/derivatives/coupling_extra_figures"
os.makedirs(OUT, exist_ok=True)
GROUPS = ["MC", "EB", "LB"]
GCOL = {"MC": "#4C72B0", "EB": "#55A868", "LB": "#C44E52"}

# ---------- 1. histogram ----------
rows = [r for r in csv.DictReader(open(ROOT + "/coupling_subject_level.tsv"), delimiter="\t") if r["in_primary_N79"] == "yes"]
outl_rows = []
fig, axes = plt.subplots(1, 2, figsize=(12, 5), dpi=150)
for ax, strat, lab in [(axes[0], "36P", "36P (primary, with GSR)"), (axes[1], "aCompCor", "aCompCor (sensitivity, no GSR)")]:
    sel = [r for r in rows if r["strategy"] == strat]
    vals = np.array([float(r["DMN_FPN_block_meanZ"]) for r in sel])
    subj = [r["subject"] for r in sel]
    grp = np.array([r["group"] for r in sel])
    q1, q3 = np.percentile(vals, [25, 75]); iqr = q3 - q1
    lo, hi = q1 - 1.5 * iqr, q3 + 1.5 * iqr
    bins = np.linspace(vals.min() - 0.01, vals.max() + 0.01, 20)
    ax.hist([vals[grp == g] for g in GROUPS], bins=bins, stacked=True,
            color=[GCOL[g] for g in GROUPS], label=GROUPS, edgecolor="white")
    ax.axvline(np.median(vals), color="black", ls="-", lw=1.2, label="median = %.3f" % np.median(vals))
    ax.axvline(lo, color="grey", ls="--", lw=1)
    ax.axvline(hi, color="grey", ls="--", lw=1, label="1.5 × IQR fences")
    for s, g, v in zip(subj, grp, vals):
        if v < lo or v > hi:
            outl_rows.append([strat, s, g, "%.4f" % v])
            ax.annotate(s.replace("sub-", ""), (v, 0), xytext=(0, 6), textcoords="offset points",
                        ha="center", fontsize=8, color="black")
    ax.set_xlabel("DMN–FPN coupling (mean Fisher z over 897 pairs)")
    ax.set_ylabel("Number of participants")
    ax.set_title("%s, N = %d" % (lab, len(vals)), fontsize=10)
    ax.legend(frameon=False, fontsize=8)
    ax.spines[["top", "right"]].set_visible(False)
fig.suptitle("Distribution of DMN–FPN coupling (primary sample), stacked by group; outliers labelled")
fig.tight_layout(); fig.savefig(OUT + "/fig_histogram_DMN_FPN_coupling.png"); plt.close(fig)
with open(OUT + "/outliers_DMN_FPN_coupling.tsv", "w", newline="") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["strategy", "subject", "group", "DMN_FPN_meanZ"])
    w.writerows(outl_rows)

# ---------- 2. heatmaps of adjusted differences (36P, from the edge-wise analysis) ----------
E = [r for r in csv.DictReader(open(ROOT + "/inferential/edge_wise_DMN_FPN.tsv"), delimiter="\t") if r["strategy"] == "36P"]
nD, nF = 39, 23
def grid(key, sign=1.0):
    return np.array([sign * float(r[key]) for r in E]).reshape(nD, nF)
# edge file contrasts are MC−EB, MC−LB and EB−LB; bilinguals minus monolinguals = −(MC−EB) and −(MC−LB)
panels = [
    ("EB − MC (early bilinguals minus monolinguals)", grid("diff_MC_minus_EB", -1.0), grid("p_MC_EB"), grid("q_MC_EB")),
    ("LB − MC (late bilinguals minus monolinguals)", grid("diff_MC_minus_LB", -1.0), grid("p_MC_LB"), grid("q_MC_LB")),
    ("LB − EB (late minus early bilinguals)", grid("diff_EB_minus_LB", -1.0), grid("p_EB_LB"), grid("q_EB_LB")),
]
vmax = max(np.nanmax(np.abs(p[1])) for p in panels)
fig, axes = plt.subplots(1, 3, figsize=(18, 9), dpi=150)
for ax, (title, d, p, q) in zip(axes, panels):
    im = ax.imshow(d, cmap="RdBu_r", vmin=-vmax, vmax=vmax, aspect="auto")
    ys, xs = np.where(p < 0.05)
    ax.scatter(xs, ys, s=10, c="black", marker="o")
    ax.set_title("%s\nuncorrected p < 0.05 marked (n = %d); FDR-significant: %d" % (title, len(ys), int(np.sum(q < 0.05))), fontsize=9)
    ax.set_xlabel("FPN parcels (23)"); ax.set_ylabel("DMN parcels (39)")
    ax.set_xticks([]); ax.set_yticks([])
    fig.colorbar(im, ax=ax, fraction=0.04, label="adjusted difference in mean z")
fig.suptitle("DMN × FPN connections: adjusted group differences (36P, primary N = 79; age, sex, retained volumes)", fontsize=11)
fig.tight_layout(); fig.savefig(OUT + "/fig_heatmap_group_differences_DMN_FPN.png"); plt.close(fig)
with open(OUT + "/group_difference_summary_36P.tsv", "w", newline="") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["contrast", "max_abs_difference", "n_uncorrected_p_lt_0.05", "n_FDR_q_lt_0.05"])
    for title, d, p, q in panels:
        w.writerow([title, "%.3f" % np.nanmax(np.abs(d)), int(np.sum(p < 0.05)), int(np.sum(q < 0.05))])
print("written to", OUT, "| outliers:", len(outl_rows))
