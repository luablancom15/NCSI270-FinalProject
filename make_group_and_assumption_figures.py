#!/usr/bin/env python3
"""(1) Group comparison plots: raw boxplots with one-way ANOVA annotated, and adjusted means with 95 % CI from the
ANCOVA (group + age + sex + retained volumes) with its test statistic annotated. (2) Assumption plots for the ANCOVA:
Q-Q plot of residuals, residuals vs fitted values (coloured by group), and residual spread by group.
Same model and sample as roi_definition/coupling/inferential/inferential_coupling.py (primary N = 79).
Read-only on analysis outputs; writes only inside assumption_figures/."""
import csv, os
import numpy as np
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = "/hickory/users/l/u/luabm/derivatives"
CDIR = ROOT + "/roi_definition/coupling"
OUT = ROOT + "/assumption_figures"
os.makedirs(OUT, exist_ok=True)
GROUPS = ["MC", "EB", "LB"]
GCOL = {"MC": "#4C72B0", "EB": "#55A868", "LB": "#C44E52"}
STAT = {  # printed from roi_definition/coupling/inferential/inferential_log.txt; used only as annotation
    "36P": dict(anova="F(2, 76) = 2.51, p = 0.088, η² = 0.06", ancova="F(2, 73) = 2.19, p = 0.120, η²p = 0.06"),
    "aCompCor": dict(anova="F(2, 76) = 0.76, p = 0.474, η² = 0.02", ancova="F(2, 73) = 1.58, p = 0.212, η²p = 0.04"),
}

sets = [r for r in csv.DictReader(open(ROOT + "/roi_definition/post_xcpd_qc/final_analysis_sets.tsv"), delimiter="\t")
        if r["PRIMARY_included"] == "yes"]
subs = [r["subject"] for r in sets]
group = np.array([r["group"] for r in sets])
pt = open("/hickory/users/l/u/luabm/NSCI270 FINAL PROJECT/participants.tsv", encoding="utf-8", errors="replace").read()
pt = pt.replace("\r\n", "\n").replace("\r", "\n")
demo = {r["participant_id"].strip()[4:]: r for r in csv.DictReader(pt.splitlines(), delimiter="\t")}
age = np.array([float(demo[s]["age"]) for s in subs])
sex = np.array([1.0 if demo[s]["sex"].strip() == "M" else 0.0 for s in subs])
mot = {r["subject"]: r for r in csv.DictReader(open(ROOT + "/roi_definition/post_xcpd_qc/subject_run_motion_censoring.tsv"), delimiter="\t")
       if r["run"] == "xcpd_36P_mincov0p20"}
retained = np.array([float(mot[s]["n_retained"]) for s in subs])
N = len(subs)
assert N == 79
coup = {}
for r in csv.DictReader(open(CDIR + "/coupling_subject_level.tsv"), delimiter="\t"):
    coup[(r["strategy"], r["subject"])] = float(r["DMN_FPN_block_meanZ"])

Xf = np.column_stack([np.ones(N), (group == "EB").astype(float), (group == "LB").astype(float),
                      age - age.mean(), sex, retained - retained.mean()])
DUM = {"MC": (0.0, 0.0), "EB": (1.0, 0.0), "LB": (0.0, 1.0)}
dfe = N - Xf.shape[1]
XtXi = np.linalg.inv(Xf.T @ Xf)
tcrit = stats.t.ppf(0.975, dfe)
rows_check = []

def fit(y):
    B, *_ = np.linalg.lstsq(Xf, y, rcond=None)
    resid = y - Xf @ B
    sigma2 = (resid ** 2).sum() / dfe
    means, ses = {}, {}
    for g in GROUPS:
        Xg = Xf.copy(); Xg[:, 1], Xg[:, 2] = DUM[g]
        m = Xg.mean(axis=0)
        means[g] = float(m @ B)
        ses[g] = float(np.sqrt(sigma2 * m @ XtXi @ m))
    return B, resid, means, ses

for strat in ["36P", "aCompCor"]:
    y = np.array([coup[(strat, s)] for s in subs])
    B, resid, means, ses = fit(y)
    fitted = Xf @ B
    rows_check.append([strat, "adjusted means", "; ".join("%s %.4f (SE %.4f)" % (g, means[g], ses[g]) for g in GROUPS)])
    shapiro_p = stats.shapiro(resid).pvalue
    lev_p = stats.levene(*[resid[group == g] for g in GROUPS], center="median").pvalue
    rows_check.append([strat, "residual checks", "Shapiro p = %.3f; Levene (residuals by group) p = %.3f" % (shapiro_p, lev_p)])

    # ---- Figure 1: raw boxplots + adjusted means with 95 % CI ----
    fig, axes = plt.subplots(1, 2, figsize=(12, 5.2), dpi=150)
    ax = axes[0]
    data = [y[group == g] for g in GROUPS]
    ax.boxplot(data, positions=[1, 2, 3], widths=0.5, showfliers=False)
    rng = np.random.default_rng(2)
    for p, g, d in zip([1, 2, 3], GROUPS, data):
        ax.scatter(p + rng.uniform(-0.1, 0.1, len(d)), d, s=16, color=GCOL[g], edgecolor="black", linewidth=0.3, zorder=3)
        ax.errorbar(p + 0.28, d.mean(), yerr=stats.sem(d) * stats.t.ppf(0.975, len(d) - 1), fmt="D", color="black", ms=4, capsize=3)
    ax.set_xticks([1, 2, 3]); ax.set_xticklabels(["MC (n=%d)" % len(data[0]), "EB (n=%d)" % len(data[1]), "LB (n=%d)" % len(data[2])])
    ax.set_ylabel("DMN–FPN coupling (mean Fisher z)")
    ax.set_title("Raw values (box = IQR, line = median; ◆ = mean ± 95 % CI)", fontsize=9)
    ax.text(0.02, 0.97, "One-way ANOVA: " + STAT[strat]["anova"], transform=ax.transAxes, fontsize=9, va="top",
            bbox=dict(boxstyle="round", fc="white", ec="grey"))
    ax.spines[["top", "right"]].set_visible(False)

    ax = axes[1]
    xs = [1, 2, 3]
    mvals = [means[g] for g in GROUPS]
    cis = [tcrit * ses[g] for g in GROUPS]
    ax.errorbar(xs, mvals, yerr=cis, fmt="none", ecolor="black", capsize=6)
    for x, g in zip(xs, GROUPS):
        ax.scatter([x], [means[g]], s=120, color=GCOL[g], zorder=3, edgecolor="black")
        ax.text(x + 0.08, means[g], "%.3f\n[%.3f, %.3f]" % (means[g], means[g] - tcrit * ses[g], means[g] + tcrit * ses[g]), fontsize=8, va="center")
    ax.set_xticks(xs); ax.set_xticklabels(GROUPS); ax.set_xlim(0.6, 3.6)
    ax.set_ylabel("Adjusted mean DMN–FPN coupling (mean Fisher z)")
    ax.set_title("Adjusted means (age, sex, retained volumes) with 95 % CI", fontsize=9)
    ax.text(0.02, 0.97, "ANCOVA group effect: " + STAT[strat]["ancova"], transform=ax.transAxes, fontsize=9, va="top",
            bbox=dict(boxstyle="round", fc="white", ec="grey"))
    ax.spines[["top", "right"]].set_visible(False)
    fig.suptitle("DMN–FPN coupling by group, %s (%s, primary N = 79)" % (strat, "primary" if strat == "36P" else "sensitivity"), fontsize=11)
    fig.tight_layout(); fig.savefig(OUT + "/fig_group_means_CI_%s.png" % strat); plt.close(fig)

    # ---- Figure 2: assumption plots ----
    fig, axes = plt.subplots(1, 3, figsize=(16, 5.2), dpi=150)
    ax = axes[0]
    (osm, osr), (slope, intercept, r) = stats.probplot(resid, dist="norm")
    ax.scatter(osm, osr, s=18, color="#444444")
    ax.plot(osm, slope * np.array(osm) + intercept, color="red", lw=1.2)
    ax.set_xlabel("Theoretical quantiles (normal)"); ax.set_ylabel("Sample quantiles (residuals)")
    ax.set_title("Q–Q plot of residuals\nShapiro–Wilk p = %.3f" % shapiro_p, fontsize=10)
    ax.spines[["top", "right"]].set_visible(False)

    ax = axes[1]
    for g in GROUPS:
        ax.scatter(fitted[group == g], resid[group == g], s=18, color=GCOL[g], label=g, edgecolor="black", linewidth=0.2)
    ax.axhline(0, color="black", lw=0.8)
    ax.set_xlabel("Fitted values (adjusted DMN–FPN coupling)"); ax.set_ylabel("Residuals")
    ax.set_title("Residuals vs fitted values\n(homogeneity: spread should not depend on fitted value)", fontsize=10)
    ax.legend(frameon=False, fontsize=8)
    ax.spines[["top", "right"]].set_visible(False)

    ax = axes[2]
    bp = ax.boxplot([resid[group == g] for g in GROUPS], positions=[1, 2, 3], widths=0.5, patch_artist=True, showfliers=True)
    for patch, g in zip(bp["boxes"], GROUPS):
        patch.set_facecolor(GCOL[g]); patch.set_alpha(0.4)
    ax.axhline(0, color="black", lw=0.8)
    ax.set_xticks([1, 2, 3]); ax.set_xticklabels(GROUPS)
    sds = [resid[group == g].std(ddof=1) for g in GROUPS]
    ax.set_title("Residuals by group (SD: %s)\nLevene p = %.3f" % (", ".join("%s %.3f" % (g, s) for g, s in zip(GROUPS, sds)), lev_p), fontsize=10)
    ax.set_ylabel("Residuals")
    ax.spines[["top", "right"]].set_visible(False)
    fig.suptitle("ANCOVA assumption checks, %s (%s)" % (strat, "primary" if strat == "36P" else "sensitivity"), fontsize=11)
    fig.tight_layout(); fig.savefig(OUT + "/fig_assumptions_residuals_%s.png" % strat); plt.close(fig)

with open(OUT + "/assumption_checks.tsv", "w", newline="") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["strategy", "check", "result"])
    w.writerows(rows_check)
print("written to", OUT)
for r in rows_check:
    print(r)
