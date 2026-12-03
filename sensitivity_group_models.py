#!/usr/bin/env python3
"""Group-effect models (one-way ANOVA and ANCOVA: group + age + sex + retained volumes) for every sensitivity set,
under both nuisance strategies. Coupling = mean Fisher z over the DMN x FPN block, recomputed from XCP-D correlation
matrices (non-censored volumes, as XCP-D does). Sets:
  P  primary: 62 parcels, coverage >= 0.20, censoring <= 50 % (N = 79)              [reference]
  A  62 parcels, coverage >= 0.20, no censoring rule (N = 81)
  B  primary minus sub-3895 and sub-3963 (N = 77)
  C  56 parcels (62 minus six driver parcels), coverage >= 0.35 (N = 89)
  D  62 parcels, coverage >= 0.35 (N = 54)
Writes only inside roi_definition/coupling/sensitivity/."""
import csv, os
import numpy as np
from scipy import stats

ROOT = "/hickory/users/l/u/luabm/derivatives"
Q = ROOT + "/roi_definition"
OUT = Q + "/coupling/sensitivity"
BASE = "sub-%s_task-rest_run-01_space-MNI152NLin2009cAsym_seg-Gordon333Ext"

sets_meta = list(csv.DictReader(open(Q + "/post_xcpd_qc/final_analysis_sets.tsv"), delimiter="\t"))
grp = {r["subject"]: r["group"] for r in sets_meta}
flags = {
    "P": ("mincov0p20", {r["subject"] for r in sets_meta if r["PRIMARY_included"] == "yes"}, "62"),
    "A": ("mincov0p20", {r["subject"] for r in sets_meta if r["SENSITIVITY_included"] == "yes"}, "62"),
    "B": ("mincov0p20", {r["subject"] for r in sets_meta if r["SENS_excl_3895_3963_included"] == "yes"}, "62"),
}
incl = list(csv.DictReader(open(Q + "/post_xcpd_qc/subject_inclusion.tsv") if os.path.exists(Q + "/post_xcpd_qc/subject_inclusion.tsv") else open(Q + "/subject_inclusion.tsv"), delimiter="\t"))
flags["C"] = ("", {r["subject"] for r in incl if r["primary_56parcels_included"] == "yes"}, "56")
flags["D"] = ("", {r["subject"] for r in incl if r["sensitivity_62parcels_included"] == "yes"}, "62")
roi62 = sorted(csv.DictReader(open(Q + "/rois_DMN_FPN.tsv"), delimiter="\t"), key=lambda r: int(r["matrix_position"]))
roi56 = list(csv.DictReader(open(Q + "/rois_primary_56.tsv"), delimiter="\t"))
roi = {"62": [(r["parcel_name"], r["network"]) for r in roi62], "56": [(r["parcel_name"], r["network"]) for r in roi56]}

pt = open("/hickory/users/l/u/luabm/NSCI270 FINAL PROJECT/participants.tsv", encoding="utf-8", errors="replace").read()
pt = pt.replace("\r\n", "\n").replace("\r", "\n")
demo = {r["participant_id"].strip()[4:]: r for r in csv.DictReader(pt.splitlines(), delimiter="\t")}
mot = {r["subject"]: r for r in csv.DictReader(open(Q + "/post_xcpd_qc/subject_run_motion_censoring.tsv"), delimiter="\t") if r["run"] == "xcpd_36P_mincov0p20"}

def block_z(path, names, networks):
    rel = list(csv.reader(open(path), delimiter="\t"))
    hdr = rel[0][1:]
    col = {n: j for j, n in enumerate(hdr)}
    rowname = [r[0] for r in rel[1:]]
    idxD = [names.index(n) for n, net in zip(names, networks) if net == "Default"]
    idxF = [names.index(n) for n, net in zip(names, networks) if net == "FrontoParietal"]
    R = np.array([[float(rel[1 + rowname.index(a)][1 + col[b]]) if rel[1 + rowname.index(a)][1 + col[b]] != "n/a" else np.nan
                   for b in names] for a in names])
    Z = np.arctanh(np.clip(R, -0.999999, 0.999999))
    blk = Z[np.ix_(idxD, idxF)]
    assert np.isfinite(blk).all(), path
    return blk.mean()

def group_models(y, g, age, sex, ret):
    lev = [y[g == k] for k in ["MC", "EB", "LB"]]
    F1, p1 = stats.f_oneway(*lev)
    ssb = sum(len(v) * (v.mean() - y.mean()) ** 2 for v in lev); sst = ((y - y.mean()) ** 2).sum()
    N = len(y)
    X = np.column_stack([np.ones(N), (g == "EB").astype(float), (g == "LB").astype(float),
                         age - age.mean(), sex, ret - ret.mean()])
    Xr = np.delete(X, [1, 2], axis=1)
    B, *_ = np.linalg.lstsq(X, y, rcond=None); rf = ((y - X @ B) ** 2).sum()
    Br, *_ = np.linalg.lstsq(Xr, y, rcond=None); rr = ((y - Xr @ Br) ** 2).sum()
    dfe = N - X.shape[1]
    F2 = ((rr - rf) / 2) / (rf / dfe); p2 = stats.f.sf(F2, 2, dfe)
    peta = (rr - rf) / ((rr - rf) + rf)
    return dict(N=N, n=[int((g == k).sum()) for k in ["MC", "EB", "LB"]],
                F1=F1, df1=N - 3, p1=p1, eta1=ssb / sst,
                F2=F2, df2=dfe, p2=p2, peta2=peta)

rows = []
for setname in ["P", "A", "B", "C", "D"]:
    run, subs, nparc = flags[setname]
    subs = sorted(subs)
    names = [n for n, _ in roi[nparc]]; nets = [t for _, t in roi[nparc]]
    for strat, base in [("36P", "xcpd_36P"), ("aCompCor", "xcpd_acompcor")]:
        folder = base + ("_" + run if run else "")
        y = np.array([block_z("%s/%s/xcp_d/sub-%s/func/%s_stat-pearsoncorrelation_relmat.tsv" % (ROOT, folder, s, BASE % s), names, nets) for s in subs])
        g = np.array([grp[s] for s in subs])
        age = np.array([float(demo[s]["age"]) for s in subs])
        sex = np.array([1.0 if demo[s]["sex"].strip() == "M" else 0.0 for s in subs])
        ret = np.array([float(mot[s]["n_retained"]) for s in subs])
        m = group_models(y, g, age, sex, ret)
        rows.append([setname, strat, nparc, m["N"], "MC %d / EB %d / LB %d" % tuple(m["n"]),
                     "F(2, %d) = %.2f" % (m["df1"], m["F1"]), "%.3f" % m["p1"], "%.3f" % m["eta1"],
                     "F(2, %d) = %.2f" % (m["df2"], m["F2"]), "%.3f" % m["p2"], "%.3f" % m["peta2"]])
        print(rows[-1], flush=True)

hdr = ["set", "strategy", "parcels_in_block", "N", "group_n", "ANOVA_F", "ANOVA_p", "ANOVA_eta2",
       "ANCOVA_F", "ANCOVA_p", "ANCOVA_partial_eta2"]
with open(OUT + "/sensitivity_group_models.tsv", "w", newline="") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(hdr); w.writerows(rows)
print("written", OUT)
