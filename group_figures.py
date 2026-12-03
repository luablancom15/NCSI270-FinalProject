#!/usr/bin/env python3
"""Descriptive group summaries of DMN–FPN coupling (primary sample N = 79; sensitivity N = 77 in the table).
- Group-averaged Fisher-z matrices (62 parcels, ordered DMN then FPN), one heatmap per group, common colour scale.
- Network-by-network summary matrix per group (intra-DMN, DMN–FPN block, intra-FPN).
- Boxplot + violin of the primary variable (DMN–FPN block mean z) by group, with individual subjects.
- Reference: intra-DMN and intra-FPN by group.
No inferential tests. Writes only inside roi_definition/coupling/."""
import csv, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
ROOT = "/hickory/users/l/u/luabm/derivatives/roi_definition/coupling"
FIG = ROOT + "/figures"
os.makedirs(FIG, exist_ok=True)
GROUPS = ["MC", "EB", "LB"]
LABEL = {"MC": "Monolingual controls (MC)", "EB": "Early-acquisition bilinguals (EB)", "LB": "Late-acquisition bilinguals (LB)"}
Z = np.load(ROOT + "/fisherz_matrices_62parcels.npz", allow_pickle=True)
names = list(Z["names"]); networks = list(Z["networks"])
order = [i for i, n in enumerate(networks) if n == "Default"] + [i for i, n in enumerate(networks) if n == "FrontoParietal"]
ordered_names = [names[i] for i in order]
nD = sum(1 for n in networks if n == "Default"); nF = len(networks) - nD
rows = list(csv.DictReader(open(ROOT + "/coupling_subject_level.tsv"), delimiter="\t"))

def stats_for(strat, group_key, primary_only=True, flag="in_primary_N79"):
    out = {}
    for g in GROUPS:
        sel = [r for r in rows if r["strategy"] == strat and r["group"] == g and (r[flag] == "yes" or not primary_only)]
        out[g] = dict(subjects=[r["subject"] for r in sel],
                      block=np.array([float(r["DMN_FPN_block_meanZ"]) for r in sel]),
                      intraD=np.array([float(r["intra_DMN_meanZ"]) for r in sel]),
                      intraF=np.array([float(r["intra_FPN_meanZ"]) for r in sel]),
                      blockR=np.array([float(r["DMN_FPN_block_meanR"]) for r in sel]))
    return out

summary_rows = []
for strat in ["36P", "aCompCor"]:
    st = stats_for(strat, None)
    # group-averaged Fisher z matrices over primary subjects
    mats = {}
    for g in GROUPS:
        subs = st[g]["subjects"]
        stack = np.stack([Z["%s_%s" % (strat.replace("aCompCor", "aCompCor"), s)] for s in subs])
        mats[g] = np.nanmean(stack, axis=0)[np.ix_(order, order)]
    vmax = max(np.nanmax(np.abs(m)) for m in mats.values())
    fig, axes = plt.subplots(1, 3, figsize=(18, 6.2), dpi=130)
    for ax, g in zip(axes, GROUPS):
        im = ax.imshow(mats[g], cmap="RdBu_r", vmin=-vmax, vmax=vmax)
        ax.axhline(nD - 0.5, color="black", lw=1.2); ax.axvline(nD - 0.5, color="black", lw=1.2)
        ax.set_title("%s\nn = %d" % (LABEL[g], len(st[g]["subjects"])), fontsize=11)
        ax.set_xticks([nD / 2 - 0.5, nD + nF / 2 - 0.5]); ax.set_xticklabels(["DMN", "FPN"])
        ax.set_yticks([nD / 2 - 0.5, nD + nF / 2 - 0.5]); ax.set_yticklabels(["DMN", "FPN"])
    cb = fig.colorbar(im, ax=axes, fraction=0.025, pad=0.02)
    cb.set_label("Mean Fisher z (group average)")
    fig.suptitle("Group-averaged DMN/FPN correlation matrices (%s, primary N = 79). Block DMN × FPN outlined." % strat, fontsize=12)
    fig.savefig("%s/heatmaps_%s.png" % (FIG, strat), bbox_inches="tight"); plt.close(fig)

    # network-by-network summary per group
    fig, axes = plt.subplots(1, 3, figsize=(12, 4), dpi=130)
    for ax, g in zip(axes, GROUPS):
        m = np.array([[st[g]["intraD"].mean(), st[g]["block"].mean()], [st[g]["block"].mean(), st[g]["intraF"].mean()]])
        im2 = ax.imshow(m, cmap="RdBu_r", vmin=-0.5, vmax=0.5)
        for (i, j), v in np.ndenumerate(m):
            ax.text(j, i, "%.3f" % v, ha="center", va="center", fontsize=11)
        ax.set_xticks([0, 1]); ax.set_xticklabels(["DMN", "FPN"]); ax.set_yticks([0, 1]); ax.set_yticklabels(["DMN", "FPN"])
        ax.set_title("%s\n(mean Fisher z)" % LABEL[g], fontsize=10)
    fig.suptitle("Network-by-network summary (%s, primary N = 79)" % strat)
    fig.savefig("%s/network_summary_%s.png" % (FIG, strat), bbox_inches="tight"); plt.close(fig)

    # primary variable: box + violin with points
    fig, ax = plt.subplots(figsize=(7.5, 5.5), dpi=130)
    data = [st[g]["block"] for g in GROUPS]
    vp = ax.violinplot(data, positions=[1, 2, 3], showmeans=False, showmedians=False, showextrema=False, widths=0.8)
    for body in vp["bodies"]:
        body.set_alpha(0.25)
    ax.boxplot(data, positions=[1, 2, 3], widths=0.25, showfliers=False)
    rng = np.random.default_rng(0)
    for i, d in enumerate(data, start=1):
        ax.scatter(i + rng.uniform(-0.08, 0.08, len(d)), d, s=12, color="black", alpha=0.6, zorder=3)
    ax.set_xticks([1, 2, 3]); ax.set_xticklabels(["MC\nn=%d" % len(data[0]), "EB\nn=%d" % len(data[1]), "LB\nn=%d" % len(data[2])])
    ax.set_ylabel("DMN–FPN coupling (mean Fisher z over 897 pairs)")
    ax.set_title("DMN–FPN coupling by group (%s, primary N = 79)" % strat)
    ax.spines[["top", "right"]].set_visible(False)
    fig.savefig("%s/coupling_by_group_%s.png" % (FIG, strat), bbox_inches="tight"); plt.close(fig)

    # reference: intra-DMN and intra-FPN by group
    fig, axes = plt.subplots(1, 2, figsize=(11, 5), dpi=130)
    for ax, key, ttl in [(axes[0], "intraD", "Intra-DMN (reference)"), (axes[1], "intraF", "Intra-FPN (reference)")]:
        d2 = [st[g][key] for g in GROUPS]
        ax.violinplot(d2, positions=[1, 2, 3], widths=0.8, showextrema=False)
        ax.boxplot(d2, positions=[1, 2, 3], widths=0.25, showfliers=False)
        for i, d in enumerate(d2, start=1):
            ax.scatter(i + rng.uniform(-0.08, 0.08, len(d)), d, s=10, color="black", alpha=0.5, zorder=3)
        ax.set_xticks([1, 2, 3]); ax.set_xticklabels(GROUPS); ax.set_title(ttl)
        ax.spines[["top", "right"]].set_visible(False)
    fig.suptitle("Within-network coupling by group, reference only (%s)" % strat)
    fig.savefig("%s/within_network_by_group_%s.png" % (FIG, strat), bbox_inches="tight"); plt.close(fig)

    for g in GROUPS:
        for key, lab in [("block", "DMN_FPN_block_meanZ"), ("intraD", "intra_DMN_meanZ"), ("intraF", "intra_FPN_meanZ")]:
            v = st[g][key]
            summary_rows.append([strat, g, lab, len(v), "%.4f" % v.mean(), "%.4f" % v.std(ddof=1),
                                 "%.4f" % np.median(v), "%.4f" % np.percentile(v, 25), "%.4f" % np.percentile(v, 75),
                                 "%.4f" % v.min(), "%.4f" % v.max()])
with open(ROOT + "/group_descriptives_primaryN79.tsv", "w", newline="") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["strategy", "group", "variable", "n", "mean", "sd", "median", "q25", "q75", "min", "max"])
    w.writerows(summary_rows)
print("figures and descriptives written")
