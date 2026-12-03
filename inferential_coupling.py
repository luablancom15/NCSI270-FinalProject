#!/usr/bin/env python3
"""Inferential analysis of DMN–FPN coupling (primary sample N = 79). Writes only inside roi_definition/coupling/inferential/.

Primary variable: mean Fisher z over the 897 DMN x FPN pairs, per subject.
Nuisance strategies: 36P (primary, with GSR); aCompCor (sensitivity, without GSR).

A. One-way ANOVA of the primary variable by group (supporting analysis).
B. ANCOVA (main model): coupling ~ group + age + sex + retained volumes (volumes left after scrubbing).
   - Group effect: F-test, comparing the full model with the model without group (2 df).
   - If the group effect is significant, pairwise contrasts (MC − EB, MC − LB, EB − LB) are interpreted,
     with Holm correction over the three pairs. They are reported regardless, but flagged as not interpreted otherwise.
   - Covariate balance by group and variance inflation factors are reported as checks.
C. Sensitivity: the same ANCOVA with aCompCor (no GSR).
D. Complementary edge-wise analysis: each of the 897 DMN–FPN connections separately, with the same covariates.
   - Omnibus group test per connection (2 df). Correction: Benjamini–Hochberg FDR over the 897 DMN–FPN omnibus tests.
   - Pairwise contrasts per connection. Correction: Benjamini–Hochberg FDR over the 2,691 DMN–FPN pairwise tests (897 x 3).
   - Intra-DMN, intra-FPN and other-network connections are not included in any correction.
"""
import csv, os
import numpy as np
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = "/hickory/users/l/u/luabm/derivatives"
CDIR = ROOT + "/roi_definition/coupling"
OUT = CDIR + "/inferential"
FIG = OUT + "/figures"
os.makedirs(FIG, exist_ok=True)
GROUPS = ["MC", "EB", "LB"]
PAIRS = [("MC", "EB"), ("MC", "LB"), ("EB", "LB")]
ALPHA = 0.05
BASE = "sub-%s_task-rest_run-01_space-MNI152NLin2009cAsym_seg-Gordon333Ext"

# ---------- data ----------
Zf = np.load(CDIR + "/fisherz_matrices_62parcels.npz", allow_pickle=True)
names = [str(x) for x in Zf["names"]]
networks = [str(x) for x in Zf["networks"]]
idxD = [i for i, n in enumerate(networks) if n == "Default"]
idxF = [i for i, n in enumerate(networks) if n == "FrontoParietal"]
assert len(idxD) == 39 and len(idxF) == 23
sets = list(csv.DictReader(open(ROOT + "/roi_definition/post_xcpd_qc/final_analysis_sets.tsv"), delimiter="\t"))
primary = [r for r in sets if r["PRIMARY_included"] == "yes"]
assert len(primary) == 79
subs = [r["subject"] for r in primary]
group = np.array([r["group"] for r in primary])
pt = open("/hickory/users/l/u/luabm/NSCI270 FINAL PROJECT/participants.tsv", encoding="utf-8", errors="replace").read()
pt = pt.replace("\r\n", "\n").replace("\r", "\n")
demo = {r["participant_id"].strip()[4:]: r for r in csv.DictReader(pt.splitlines(), delimiter="\t")}
age = np.array([float(demo[s]["age"]) for s in subs])
sex = np.array([1.0 if demo[s]["sex"].strip() == "M" else 0.0 for s in subs])
ret_rows = {r["subject"]: r for r in csv.DictReader(open(CDIR + "/../post_xcpd_qc/subject_run_motion_censoring.tsv"), delimiter="\t")
            if r["run"] == "xcpd_36P_mincov0p20"}
retained = np.array([float(ret_rows[s]["n_retained"]) for s in subs])
age_c = age - age.mean()
ret_c = retained - retained.mean()
N = len(subs)

def edges_matrix(strat):
    """N x 897 matrix of Fisher z, DMN (row-major) x FPN, plus edge labels."""
    Y = np.zeros((N, len(idxD) * len(idxF)))
    for k, s in enumerate(subs):
        z = Zf["%s_%s" % (strat, s)]
        blk = z[np.ix_(idxD, idxF)]
        assert np.isfinite(blk).all(), "non-finite value in DMN x FPN block for %s %s" % (strat, s)
        Y[k] = blk.ravel()
    labels = [(names[i], names[j]) for i in idxD for j in idxF]
    return Y, labels

def design(full=True):
    cols = [np.ones(N)]
    if full:
        cols += [(group == "EB").astype(float), (group == "LB").astype(float)]
    cols += [age_c, sex, ret_c]
    return np.column_stack(cols)

Xf = design(True)
Xr = design(False)
DUM = {"MC": (0.0, 0.0), "EB": (1.0, 0.0), "LB": (0.0, 1.0)}

def bh(p):
    p = np.asarray(p, dtype=float)
    n = p.size
    o = np.argsort(p)
    q = p[o] * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(n)
    out[o] = np.minimum(q, 1.0)
    return out

def holm(p):
    p = np.asarray(p, dtype=float)
    m = p.size
    o = np.argsort(p)
    adj = np.empty(m)
    run = 0.0
    for rank, i in enumerate(o):
        run = max(run, (m - rank) * p[i])
        adj[i] = min(1.0, run)
    return adj

def fit(Y):
    """Y: N x K. Returns full-model betas, RSS full and reduced, sigma2, dfe, (X'X)^-1, and contrast machinery."""
    n, p = Xf.shape
    dfe = n - p
    Bf, *_ = np.linalg.lstsq(Xf, Y, rcond=None)
    rssf = ((Y - Xf @ Bf) ** 2).sum(axis=0)
    Br, *_ = np.linalg.lstsq(Xr, Y, rcond=None)
    rssr = ((Y - Xr @ Br) ** 2).sum(axis=0)
    sigma2 = rssf / dfe
    XtXi = np.linalg.inv(Xf.T @ Xf)
    # mean design rows for each group (marginal / least-squares means)
    means = {}
    for g in GROUPS:
        Xg = Xf.copy()
        Xg[:, 1], Xg[:, 2] = DUM[g]
        means[g] = Xg.mean(axis=0)
    L = np.array([means[a] - means[b] for a, b in PAIRS])    # 3 x p
    c = np.einsum("kp,pq,kq->k", L, XtXi, L)                  # 3
    return dict(B=Bf, rssf=rssf, rssr=rssr, sigma2=sigma2, dfe=dfe, L=L, c=c, means=means, XtXi=XtXi)

def omnibus_and_pairwise(Y):
    res = fit(Y)
    dfe = res["dfe"]
    ss_g = res["rssr"] - res["rssf"]
    F = (ss_g / 2) / (res["rssf"] / dfe)
    p_omn = stats.f.sf(F, 2, dfe)
    peta2 = ss_g / (ss_g + res["rssf"])
    diffs = res["L"] @ res["B"]                                # 3 x K
    se = np.sqrt(res["sigma2"][None, :] * res["c"][:, None])   # 3 x K
    t = diffs / se
    p_pair = 2 * stats.t.sf(np.abs(t), dfe)
    d = diffs / np.sqrt(res["sigma2"])[None, :]
    return dict(F=F, p_omn=p_omn, peta2=peta2, diffs=diffs, se=se, t=t, p_pair=p_pair, d=d, dfe=dfe, res=res)

# ---------- A. one-way ANOVA (supporting) ----------
def one_way(strat):
    Y, _ = edges_matrix(strat)
    y = Y.mean(axis=1)
    groups_vals = [y[group == g] for g in GROUPS]
    F, p = stats.f_oneway(*groups_vals)
    ssb = sum(len(v) * (v.mean() - y.mean()) ** 2 for v in groups_vals)
    sst = ((y - y.mean()) ** 2).sum()
    lev = stats.levene(*groups_vals, center="median")
    return dict(F=F, df1=2, df2=N - 3, p=p, eta2=ssb / sst,
                means={g: (v.mean(), v.std(ddof=1), len(v)) for g, v in zip(GROUPS, groups_vals)},
                levene_p=lev.pvalue)

# ---------- B/C. ANCOVA main model and sensitivity ----------
def ancova(strat):
    Y, _ = edges_matrix(strat)
    y = Y.mean(axis=1, keepdims=True)
    r = omnibus_and_pairwise(y)
    res = r["res"]
    beta = res["B"][:, 0]
    dfe = res["dfe"]
    se_all = np.sqrt(res["sigma2"][0] * np.diag(res["XtXi"]))
    names_cov = ["intercept", "EB vs MC", "LB vs MC", "age (centred)", "sex (M=1)", "retained volumes (centred)"]
    coefs = []
    for k, nm in enumerate(names_cov):
        t = beta[k] / se_all[k]
        coefs.append((nm, beta[k], se_all[k], 2 * stats.t.sf(abs(t), dfe)))
    means = {g: float(res["means"][g] @ beta) for g in GROUPS}
    means_se = {g: float(np.sqrt(res["sigma2"][0] * res["means"][g] @ res["XtXi"] @ res["means"][g])) for g in GROUPS}
    pair_p = r["p_pair"][:, 0]
    pair_holm = holm(pair_p)
    pairs = []
    for k, (a, b) in enumerate(PAIRS):
        diff = r["diffs"][k, 0]; se = r["se"][k, 0]
        tcrit = stats.t.ppf(0.975, dfe)
        pairs.append(dict(contrast="%s − %s" % (a, b), diff=diff, ci_lo=diff - tcrit * se, ci_hi=diff + tcrit * se,
                          p=pair_p[k], p_holm=pair_holm[k], d=r["d"][k, 0]))
    sigma = np.sqrt(res["sigma2"][0])
    # covariate balance and VIF
    bal = dict(age_F=stats.f_oneway(*[age[group == g] for g in GROUPS]),
               ret_F=stats.f_oneway(*[retained[group == g] for g in GROUPS]))
    tab = np.array([[np.sum((group == g) & (sex == v)) for v in (0.0, 1.0)] for g in GROUPS])
    bal["sex_chi2"] = stats.chi2_contingency(tab)
    vif = {}
    Xnog = design(True)
    for nm, col in [("age_c", 3), ("sex", 4), ("ret_c", 5)]:
        others = np.delete(Xnog, col, axis=1)
        yv = Xnog[:, col]
        b, *_ = np.linalg.lstsq(others, yv, rcond=None)
        resid = yv - others @ b
        r2 = 1 - (resid ** 2).sum() / ((yv - yv.mean()) ** 2).sum()
        vif[nm] = 1 / (1 - r2)
    resid_full = (y[:, 0] - Xf @ beta)
    shapiro_p = stats.shapiro(resid_full).pvalue
    return dict(omn_F=r["F"][0], omn_df=(2, dfe), omn_p=r["p_omn"][0], omn_peta2=r["peta2"][0],
                coefs=coefs, means=means, means_se=means_se, pairs=pairs, sigma=sigma, bal=bal, vif=vif,
                shapiro_p=shapiro_p, dfe=dfe)

# ---------- D. edge-wise ----------
def edgewise(strat):
    Y, labels = edges_matrix(strat)
    r = omnibus_and_pairwise(Y)
    q_omn = bh(r["p_omn"])
    flat_p = r["p_pair"].ravel()          # 3 x 897 flattened
    q_pair_flat = bh(flat_p)
    q_pair = q_pair_flat.reshape(3, -1)
    rows = []
    for e, (dn, fn) in enumerate(labels):
        rows.append(dict(DMN=dn, FPN=fn, F=r["F"][e], p_omnibus=r["p_omn"][e], q_omnibus=q_omn[e],
                         partial_eta2=r["peta2"][e],
                         diff_MC_minus_EB=r["diffs"][0, e], p_MC_EB=r["p_pair"][0, e], q_MC_EB=q_pair[0, e], d_MC_EB=r["d"][0, e],
                         diff_MC_minus_LB=r["diffs"][1, e], p_MC_LB=r["p_pair"][1, e], q_MC_LB=q_pair[1, e], d_MC_LB=r["d"][1, e],
                         diff_EB_minus_LB=r["diffs"][2, e], p_EB_LB=r["p_pair"][2, e], q_EB_LB=q_pair[2, e], d_EB_LB=r["d"][2, e]))
    return rows, r, q_omn, q_pair

def heatmap(strat, rows, r, q_omn, q_pair):
    nD, nF = 39, 23
    def mat(vals):
        return np.array(vals).reshape(nD, nF)
    omn = -np.log10(np.maximum(q_omn, 1e-300))
    fig, axes = plt.subplots(2, 2, figsize=(13, 16), dpi=120)
    ax = axes[0, 0]
    im = ax.imshow(mat(omn), cmap="magma_r", aspect="auto")
    ax.set_title("Omnibus group effect: −log10(q, FDR) per connection\n(line at q = 0.05 → −log10 = %.2f)" % -np.log10(0.05), fontsize=10)
    fig.colorbar(im, ax=ax, fraction=0.04)
    for k, (a, b) in enumerate(PAIRS):
        ax = axes[(k + 1) // 2, (k + 1) % 2]
        d = mat(r["diffs"][k])
        m = mat(q_pair[k])
        vmax = np.max(np.abs(d[m < ALPHA])) if (m < ALPHA).any() else np.max(np.abs(d))
        show = np.where(m < ALPHA, d, np.nan)
        cmap = plt.get_cmap("RdBu_r").copy(); cmap.set_bad("#d9d9d9")
        im = ax.imshow(np.ma.masked_invalid(show), cmap=cmap, vmin=-vmax, vmax=vmax, aspect="auto")
        ax.set_title("%s − %s (adjusted difference in mean z)\ngrey = not significant (q ≥ 0.05, FDR over 2,691 tests)" % (a, b), fontsize=10)
        fig.colorbar(im, ax=ax, fraction=0.04)
    for ax in axes.ravel():
        ax.set_xlabel("FPN parcels (23)"); ax.set_ylabel("DMN parcels (39)")
        ax.set_xticks([]); ax.set_yticks([])
    fig.suptitle("DMN × FPN connections, %s, primary N = 79, adjusted for age, sex, retained volumes" % strat, fontsize=12)
    fig.savefig("%s/edge_heatmap_%s.png" % (FIG, strat), bbox_inches="tight")
    plt.close(fig)

# ---------- run ----------
out_lines = []
def w(line=""):
    out_lines.append(line)
    print(line, flush=True)

w("=== A. One-way ANOVA (supporting), primary variable = mean z over 897 DMN–FPN pairs")
anova_rows = []
for strat in ["36P", "aCompCor"]:
    a = one_way(strat)
    w("%s: F(%d, %d) = %.3f, p = %.4f, eta2 = %.4f; Levene p = %.3f" % (strat, a["df1"], a["df2"], a["F"], a["p"], a["eta2"], a["levene_p"]))
    for g in GROUPS:
        m, sd, n = a["means"][g]
        w("    %s: mean %.4f, SD %.4f, n %d" % (g, m, sd, n))
    anova_rows.append([strat, "%.4f" % a["F"], a["df1"], a["df2"], "%.5f" % a["p"], "%.4f" % a["eta2"], "%.4f" % a["levene_p"]])

w("")
w("=== B. ANCOVA main model (36P): coupling ~ group + age + sex + retained volumes")
main = {}
for strat in ["36P", "aCompCor"]:
    m = ancova(strat)
    main[strat] = m
    tag = "MAIN (primary 36P)" if strat == "36P" else "SENSITIVITY (aCompCor, no GSR)"
    w("--- %s" % tag)
    w("Group effect: F(%d, %d) = %.3f, p = %.4f, partial eta2 = %.4f" % (m["omn_df"][0], m["omn_df"][1], m["omn_F"], m["omn_p"], m["omn_peta2"]))
    w("Covariates:")
    for nm, b, se, p in m["coefs"][1:]:
        w("    %s: b = %.4f, SE = %.4f, p = %.4f" % (nm, b, se, p))
    w("Adjusted means (LS means, mean z): " + "; ".join("%s %.4f (SE %.4f)" % (g, m["means"][g], m["means_se"][g]) for g in GROUPS))
    interpret = m["omn_p"] < ALPHA
    w("Pairwise contrasts (Holm over 3 pairs)%s:" % ("" if interpret else " — NOT INTERPRETED, group effect not significant"))
    for pr in m["pairs"]:
        w("    %s: diff = %.4f, 95%% CI [%.4f, %.4f], p = %.4f, p_Holm = %.4f, d = %.3f" % (
            pr["contrast"], pr["diff"], pr["ci_lo"], pr["ci_hi"], pr["p"], pr["p_holm"], pr["d"]))
    w("Checks: groups balance: age F p = %.3f; retained volumes F p = %.3f; sex chi2 p = %.3f" % (
        m["bal"]["age_F"].pvalue, m["bal"]["ret_F"].pvalue, m["bal"]["sex_chi2"][1]))
    w("VIF: " + ", ".join("%s %.2f" % (k, v) for k, v in m["vif"].items()))
    w("Shapiro-Wilk p (residuals) = %.3f" % m["shapiro_p"])

ancova_rows = []
for strat, m in main.items():
    ancova_rows.append([strat, "group", "%.4f" % m["omn_F"], "2,%d" % m["omn_df"][1], "%.5f" % m["omn_p"], "%.4f" % m["omn_peta2"], "", "", "", ""])
    for nm, b, se, p in m["coefs"][1:]:
        ancova_rows.append([strat, nm, "", "", "", "", "%.4f" % b, "%.4f" % se, "%.5f" % p, ""])
    for g in GROUPS:
        ancova_rows.append([strat, "adjusted mean %s" % g, "", "", "", "", "%.4f" % m["means"][g], "%.4f" % m["means_se"][g], "", ""])
    for pr in m["pairs"]:
        ancova_rows.append([strat, "contrast " + pr["contrast"], "", "", "", "", "%.4f" % pr["diff"], "[%.4f, %.4f]" % (pr["ci_lo"], pr["ci_hi"]),
                            "%.5f" % pr["p"], "%.5f" % pr["p_holm"] + "; d=%.3f" % pr["d"]])
with open(OUT + "/ancova_main_and_sensitivity.tsv", "w", newline="") as f:
    wr = csv.writer(f, delimiter="\t", lineterminator="\n")
    wr.writerow(["strategy", "term", "F", "df", "p", "partial_eta2", "estimate_or_mean", "SE_or_CI", "p_raw", "p_Holm_and_d"])
    wr.writerows(ancova_rows)
with open(OUT + "/anova_oneway.tsv", "w", newline="") as f:
    wr = csv.writer(f, delimiter="\t", lineterminator="\n")
    wr.writerow(["strategy", "F", "df1", "df2", "p", "eta2", "levene_p"])
    wr.writerows(anova_rows)

w("")
w("=== D. Edge-wise DMN–FPN connections (897), same covariates; FDR over 897 omnibus and 2,691 pairwise tests")
edge_all = []
for strat in ["36P", "aCompCor"]:
    rows, r, q_omn, q_pair = edgewise(strat)
    n_omn = int(np.sum(q_omn < ALPHA))
    n_pair = [int(np.sum(q_pair[k] < ALPHA)) for k in range(3)]
    w("%s: omnibus q < 0.05: %d of 897 connections; pairwise q < 0.05: MC−EB %d, MC−LB %d, EB−LB %d" % (strat, n_omn, *n_pair))
    for rr in rows:
        rr["strategy"] = strat
        edge_all.append(rr)
    heatmap(strat, rows, r, q_omn, q_pair)
    sig = [rr for rr in rows if rr["q_omnibus"] < ALPHA or min(rr["q_MC_EB"], rr["q_MC_LB"], rr["q_EB_LB"]) < ALPHA]
    for rr in sig:
        w("  %s | %s x %s | omnibus q = %.4f, partial eta2 = %.3f | MC−EB %.3f (q %.4f) | MC−LB %.3f (q %.4f) | EB−LB %.3f (q %.4f)" % (
            strat, rr["DMN"], rr["FPN"], rr["q_omnibus"], rr["partial_eta2"],
            rr["diff_MC_minus_EB"], rr["q_MC_EB"], rr["diff_MC_minus_LB"], rr["q_MC_LB"], rr["diff_EB_minus_LB"], rr["q_EB_LB"]))

cols = ["strategy", "DMN", "FPN", "F", "p_omnibus", "q_omnibus", "partial_eta2",
        "diff_MC_minus_EB", "p_MC_EB", "q_MC_EB", "d_MC_EB", "diff_MC_minus_LB", "p_MC_LB", "q_MC_LB", "d_MC_LB",
        "diff_EB_minus_LB", "p_EB_LB", "q_EB_LB", "d_EB_LB"]
with open(OUT + "/edge_wise_DMN_FPN.tsv", "w", newline="") as f:
    wr = csv.writer(f, delimiter="\t", lineterminator="\n")
    wr.writerow(cols)
    for rr in edge_all:
        wr.writerow([rr["strategy"] if k == "strategy" else (("%.6g" % rr[k]) if isinstance(rr[k], float) else rr[k]) for k in cols])
with open(OUT + "/inferential_log.txt", "w") as f:
    f.write("\n".join(out_lines) + "\n")
print("inferential analysis written to", OUT)
