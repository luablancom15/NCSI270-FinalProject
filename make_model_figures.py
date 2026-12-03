#!/usr/bin/env python3
"""Model figures for DMN–FPN coupling (primary N = 79; 36P primary, aCompCor sensitivity).
 1. Estimated marginal means by group adjusted for age, sex and mean FD (variant requested), with 95 % CI;
    the main-model means (age, sex, retained volumes) are shown for comparison.
 2. Forest plot of the main-model coefficients with 95 % CI (36P and aCompCor).
 3. Partial regression (added-variable) plots for age, sex and retained volumes (36P main model).
 4. 36P vs aCompCor: adjusted group means with 95 % CI, side by side (sensitivity comparison).
 5. Scatter of mean FD vs coupling, coloured by group (36P), with Spearman rho.
 6. Pairwise adjusted differences with 95 % CI (MC−EB, MC−LB, EB−LB), both strategies.
 7. DMN × FPN matrix (39 × 23) coloured by the omnibus partial eta² per connection; FDR-significant connections marked.
Read-only on analysis outputs; writes only inside model_figures/."""
import csv, os
import numpy as np
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = "/hickory/users/l/u/luabm/derivatives"
CDIR = ROOT + "/roi_definition/coupling"
OUT = ROOT + "/model_figures"
os.makedirs(OUT, exist_ok=True)
GROUPS = ["MC", "EB", "LB"]
GCOL = {"MC": "#4C72B0", "EB": "#55A868", "LB": "#C44E52"}
PAIRS = [("MC", "EB"), ("MC", "LB"), ("EB", "LB")]
DUM = {"MC": (0.0, 0.0), "EB": (1.0, 0.0), "LB": (0.0, 1.0)}

sets = [r for r in csv.DictReader(open(ROOT + "/roi_definition/post_xcpd_qc/final_analysis_sets.tsv"), delimiter="\t")
        if r["PRIMARY_included"] == "yes"]
subs = [r["subject"] for r in sets]
N = len(subs); assert N == 79
group = np.array([r["group"] for r in sets])
pt = open("/hickory/users/l/u/luabm/NSCI270 FINAL PROJECT/participants.tsv", encoding="utf-8", errors="replace").read()
pt = pt.replace("\r\n", "\n").replace("\r", "\n")
demo = {r["participant_id"].strip()[4:]: r for r in csv.DictReader(pt.splitlines(), delimiter="\t")}
age = np.array([float(demo[s]["age"]) for s in subs])
sex = np.array([1.0 if demo[s]["sex"].strip() == "M" else 0.0 for s in subs])
mot = {r["subject"]: r for r in csv.DictReader(open(ROOT + "/roi_definition/post_xcpd_qc/subject_run_motion_censoring.tsv"), delimiter="\t")
       if r["run"] == "xcpd_36P_mincov0p20"}
retained = np.array([float(mot[s]["n_retained"]) for s in subs])
fd = np.array([float(mot[s]["mean_FD"]) for s in subs])
coup = {}
for r in csv.DictReader(open(CDIR + "/coupling_subject_level.tsv"), delimiter="\t"):
    coup[(r["strategy"], r["subject"])] = float(r["DMN_FPN_block_meanZ"])
Y = {st: np.array([coup[(st, s)] for s in subs]) for st in ["36P", "aCompCor"]}

age_c = age - age.mean(); ret_c = retained - retained.mean(); fd_c = fd - fd.mean()
grp_cols = [(group == "EB").astype(float), (group == "LB").astype(float)]
X_main = np.column_stack([np.ones(N), grp_cols[0], grp_cols[1], age_c, sex, ret_c])
X_fd = np.column_stack([np.ones(N), grp_cols[0], grp_cols[1], age_c, sex, fd_c])
TERMS = ["intercept", "EB vs MC", "LB vs MC", "age (per year)", "sex (M vs F)", "retained volumes (per volume)"]

def ols(X, y):
    n, p = X.shape; dfe = n - p
    B, *_ = np.linalg.lstsq(X, y, rcond=None)
    res = y - X @ B
    s2 = (res ** 2).sum() / dfe
    XtXi = np.linalg.inv(X.T @ X)
    se = np.sqrt(s2 * np.diag(XtXi))
    return B, se, dfe, res, s2, XtXi

def lsmeans(X, B, s2, XtXi, dfe):
    out = {}
    t = stats.t.ppf(0.975, dfe)
    for g in GROUPS:
        Xg = X.copy(); Xg[:, 1], Xg[:, 2] = DUM[g]
        m = Xg.mean(axis=0)
        est = float(m @ B); se = float(np.sqrt(s2 * m @ XtXi @ m))
        out[g] = (est, est - t * se, est + t * se)
    return out

def contrasts(X, B, s2, XtXi, dfe):
    lm = {}
    for g in GROUPS:
        Xg = X.copy(); Xg[:, 1], Xg[:, 2] = DUM[g]
        lm[g] = Xg.mean(axis=0)
    t = stats.t.ppf(0.975, dfe)
    rows = []
    for a, b in PAIRS:
        L = lm[a] - lm[b]
        d = float(L @ B); se = float(np.sqrt(s2 * L @ XtXi @ L))
        p = 2 * stats.t.sf(abs(d / se), dfe)
        rows.append((a, b, d, d - t * se, d + t * se, p))
    return rows

main = {st: ols(X_main, Y[st]) for st in Y}
fdm = {st: ols(X_fd, Y[st]) for st in Y}
t73 = stats.t.ppf(0.975, N - 6)

# ---------- 1. EMMs adjusted for age, sex, FD (variant), with main-model means for comparison ----------
fig, axes = plt.subplots(1, 2, figsize=(12, 5.2), dpi=150)
for ax, st, title in [(axes[0], "36P", "36P (primary)"), (axes[1], "aCompCor", "aCompCor (sensitivity)")]:
    B, se, dfe, res, s2, XtXi = fdm[st]
    em = lsmeans(X_fd, B, s2, XtXi, dfe)
    B2, se2, dfe2, res2, s22, XtXi2 = main[st]
    em2 = lsmeans(X_main, B2, s22, XtXi2, dfe2)
    for i, g in enumerate(GROUPS):
        est, lo, hi = em[g]
        ax.errorbar(i + 1 - 0.1, est, yerr=[[est - lo], [hi - est]], fmt="o", color=GCOL[g], ms=8, capsize=5, mec="black",
                    label=("adjusted for age, sex, mean FD (variant)" if i == 0 else None))
        ax.text(i + 1 - 0.1, hi + 0.002, "%.3f" % est, ha="right", fontsize=8)
        e2, lo2, hi2 = em2[g]
        ax.errorbar(i + 1 + 0.12, e2, yerr=[[e2 - lo2], [hi2 - e2]], fmt="s", color="white", mec=GCOL[g], ecolor="grey", ms=7, capsize=4, mew=1.5,
                    label=("main model (age, sex, retained volumes)" if i == 0 else None))
    ax.set_xticks([1, 2, 3]); ax.set_xticklabels(["MC", "EB", "LB"]); ax.set_xlim(0.5, 3.5)
    ax.axhline(0, color="black", lw=0.6)
    ax.set_ylabel("Estimated marginal mean DMN–FPN coupling (mean Fisher z)")
    ax.set_title(title, fontsize=10)
    ax.legend(frameon=False, fontsize=8, loc="upper right")
    ax.spines[["top", "right"]].set_visible(False)
fig.suptitle("Estimated marginal means by group with 95 % CI (filled: FD-adjusted variant; open: main model)", fontsize=10)
fig.tight_layout(); fig.savefig(OUT + "/fig1_EMM_by_group_FD_adjusted.png"); plt.close(fig)

# ---------- 2. forest plot of main-model coefficients ----------
fig, ax = plt.subplots(figsize=(9, 5), dpi=150)
terms = TERMS[1:]
yy = np.arange(len(terms))[::-1]
for st, off, col in [("36P", 0.15, "#1f77b4"), ("aCompCor", -0.15, "#ff7f0e")]:
    B, se, dfe, res, s2, XtXi = main[st]
    for k in range(1, len(TERMS)):
        b = B[k]; lo = b - t73 * se[k]; hi = b + t73 * se[k]
        ax.errorbar(b, yy[k - 1] + off, xerr=[[b - lo], [hi - b]], fmt="o", color=col, ms=6, capsize=4,
                    label=(("%s (primary)" if st == "36P" else "%s (sensitivity)") % st if k == 1 else None))
ax.axvline(0, color="black", lw=0.8, ls="--")
ax.set_yticks(yy); ax.set_yticklabels(terms)
ax.set_xlabel("Coefficient with 95 % CI (units differ by term)")
ax.set_title("Forest plot: main ANCOVA coefficients (reference group MC)", fontsize=10)
ax.legend(frameon=False, fontsize=8)
ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout(); fig.savefig(OUT + "/fig2_forest_plot_coefficients.png"); plt.close(fig)

# ---------- 3. partial regression (added-variable) plots, 36P main model ----------
B, se, dfe, res, s2, XtXi = main["36P"]
y = Y["36P"]
fig, axes = plt.subplots(1, 3, figsize=(15, 5), dpi=150)
for ax, (k, nm) in zip(axes, [(3, "age (per year)"), (4, "sex (M vs F)"), (5, "retained volumes (per volume)")]):
    others = np.delete(X_main, k, axis=1)
    ry = y - others @ np.linalg.lstsq(others, y, rcond=None)[0]
    rx = X_main[:, k] - others @ np.linalg.lstsq(others, X_main[:, k], rcond=None)[0]
    ax.scatter(rx, ry, s=18, color="#444444")
    slope = np.polyfit(rx, ry, 1)[0]
    xs = np.linspace(rx.min(), rx.max(), 50)
    ax.plot(xs, slope * xs + (ry.mean() - slope * rx.mean()), color="red", lw=1.2)
    p = 2 * stats.t.sf(abs(B[k] / se[k]), dfe)
    ax.set_xlabel("%s, residual" % nm); ax.set_ylabel("DMN–FPN coupling, residual")
    ax.set_title("%s\nb = %.4f, p = %.3f" % (nm, B[k], p), fontsize=10)
    ax.spines[["top", "right"]].set_visible(False)
fig.suptitle("Partial regression (added-variable) plots, 36P main model: each covariate adjusted for the others and group", fontsize=10)
fig.tight_layout(); fig.savefig(OUT + "/fig3_partial_regression_36P.png"); plt.close(fig)

# ---------- 4. 36P vs aCompCor: adjusted group means with CI ----------
fig, axes = plt.subplots(1, 2, figsize=(12, 5), dpi=150)
for ax, st, gtxt in [(axes[0], "36P", "Primary (36P, with GSR): ANCOVA group F(2, 73) = 2.19, p = 0.120"),
                     (axes[1], "aCompCor", "Sensitivity (aCompCor, no GSR): ANCOVA group F(2, 73) = 1.58, p = 0.212")]:
    B, se, dfe, res, s2, XtXi = main[st]
    em = lsmeans(X_main, B, s2, XtXi, dfe)
    for i, g in enumerate(GROUPS):
        est, lo, hi = em[g]
        ax.errorbar(i + 1, est, yerr=[[est - lo], [hi - est]], fmt="o", color=GCOL[g], ms=9, capsize=6, mec="black")
        ax.text(i + 1.12, est, "%.3f [%.3f, %.3f]" % (est, lo, hi), fontsize=8, va="center")
    ax.set_xticks([1, 2, 3]); ax.set_xticklabels(["MC", "EB", "LB"]); ax.set_xlim(0.6, 3.9)
    ax.set_ylabel("Adjusted mean DMN–FPN coupling (mean Fisher z)")
    ax.set_title(gtxt, fontsize=9)
    ax.spines[["top", "right"]].set_visible(False)
fig.suptitle("36P vs aCompCor: group effects (same model, same N = 79). Levels differ by strategy; compare the pattern", fontsize=10)
fig.tight_layout(); fig.savefig(OUT + "/fig4_36P_vs_aCompCor_group_effects.png"); plt.close(fig)

# ---------- 5. scatter FD vs coupling, coloured by group (36P) ----------
rho, p_rho = stats.spearmanr(fd, y)
fig, ax = plt.subplots(figsize=(7.5, 5.5), dpi=150)
for g in GROUPS:
    m = group == g
    ax.scatter(fd[m], y[m], s=26, color=GCOL[g], edgecolor="black", linewidth=0.3, label="%s (n=%d)" % (g, m.sum()))
ax.set_xlabel("Mean framewise displacement (mm)")
ax.set_ylabel("DMN–FPN coupling, 36P (mean Fisher z)")
ax.set_title("Motion vs coupling (primary N = 79)\nSpearman ρ = %.3f, p = %.3f" % (rho, p_rho), fontsize=10)
ax.legend(frameon=False, fontsize=9)
ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout(); fig.savefig(OUT + "/fig5_scatter_FD_vs_coupling_by_group.png"); plt.close(fig)

# ---------- 6. pairwise differences with adjusted CIs ----------
fig, axes = plt.subplots(1, 2, figsize=(12, 4.8), dpi=150, sharex=True)
for ax, st, title in [(axes[0], "36P", "36P (primary)"), (axes[1], "aCompCor", "aCompCor (sensitivity)")]:
    B, se, dfe, res, s2, XtXi = main[st]
    rows = contrasts(X_main, B, s2, XtXi, dfe)
    for i, (a, b, d, lo, hi, p) in enumerate(rows):
        yv = len(rows) - 1 - i
        ax.errorbar(d, yv, xerr=[[d - lo], [hi - d]], fmt="o", color="black", capsize=5, ms=7)
        ax.text(hi + 0.004, yv, "diff = %.3f, p = %.3f" % (d, p), fontsize=8, va="center")
    ax.axvline(0, color="red", ls="--", lw=0.9)
    ax.set_yticks([2, 1, 0]); ax.set_yticklabels(["%s − %s" % (a, b) for a, b, *_ in rows])
    ax.set_xlabel("Adjusted difference in mean Fisher z (95 % CI)")
    ax.set_title("%s: pairwise contrasts (uncorrected p shown; Holm-adjusted values in the report)" % title, fontsize=9)
    ax.spines[["top", "right"]].set_visible(False)
fig.suptitle("Pairwise adjusted differences. Not interpreted as group differences: omnibus group effect not significant", fontsize=10)
fig.tight_layout(); fig.savefig(OUT + "/fig6_pairwise_differences_CI.png"); plt.close(fig)

# ---------- 7. DMN x FPN matrix coloured by omnibus partial eta2, FDR-significant marked ----------
E = list(csv.DictReader(open(CDIR + "/inferential/edge_wise_DMN_FPN.tsv"), delimiter="\t"))
nD, nF = 39, 23
fig, axes = plt.subplots(1, 2, figsize=(14, 9), dpi=150)
for ax, st in [(axes[0], "36P"), (axes[1], "aCompCor")]:
    rows = [r for r in E if r["strategy"] == st]
    eta = np.array([float(r["partial_eta2"]) for r in rows]).reshape(nD, nF)
    q = np.array([float(r["q_omnibus"]) for r in rows]).reshape(nD, nF)
    im = ax.imshow(eta, cmap="viridis", vmin=0, vmax=max(0.25, eta.max()), aspect="auto")
    ys, xs = np.where(q < 0.05)
    if len(ys):
        ax.scatter(xs, ys, marker="*", s=120, color="red", edgecolor="white")
    ax.set_title("%s: omnibus partial η² per connection\nFDR-significant connections (q < 0.05): %d" % (st, len(ys)), fontsize=10)
    ax.set_xlabel("FPN parcels (23)"); ax.set_ylabel("DMN parcels (39)")
    ax.set_xticks([]); ax.set_yticks([])
    fig.colorbar(im, ax=ax, fraction=0.04, label="partial η²")
fig.suptitle("DMN × FPN connections (897) coloured by effect size; red stars = connections surviving FDR (none)", fontsize=10)
fig.tight_layout(); fig.savefig(OUT + "/fig7_edge_effect_size_matrix_FDR_marked.png"); plt.close(fig)

with open(OUT + "/model_figures_notes.txt", "w") as f:
    f.write("EMM figure (fig1) uses mean FD as covariate (variant requested); the main model uses retained volumes.\n")
    f.write("Spearman rho (mean FD vs coupling, 36P): %.3f, p = %.3f\n" % (rho, p_rho))
    f.write("corr(mean FD, retained volumes) = %.3f\n" % np.corrcoef(fd, retained)[0, 1])
print("written to", OUT, "| rho FD vs coupling = %.3f (p = %.3f)" % (rho, p_rho))
print("corr(mean FD, retained volumes) = %.3f" % np.corrcoef(fd, retained)[0, 1])
