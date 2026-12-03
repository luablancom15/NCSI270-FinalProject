#!/usr/bin/env python3
"""Subject-level DMN–FPN coupling (descriptive pipeline step).
For each subject and strategy (36P, aCompCor; run xcpd_*_mincov0p20):
  1. Pearson correlation between the mean time series of every pair of the 62 DMN/FPN parcels (recomputed here),
     checked against the correlation matrix saved by XCP-D.
  2. Fisher z = arctanh(r).
  3. Primary variable: mean z over the DMN x FPN block (39 x 23 = 897 pairs, both hemispheres).
  4. Reference only: mean z within DMN (upper triangle, 741 pairs) and within FPN (upper triangle, 253 pairs).
Parcels with no value (coverage below 0.20) are excluded from the pairs they belong to; the number of pairs used is recorded.
Writes only inside roi_definition/coupling/."""
import csv, os
import numpy as np
ROOT = "/hickory/users/l/u/luabm/derivatives"
OUT = ROOT + "/roi_definition/coupling"
BASE = "sub-%s_task-rest_run-01_space-MNI152NLin2009cAsym_seg-Gordon333Ext"
RUNS = {"36P": "xcpd_36P_mincov0p20", "aCompCor": "xcpd_acompcor_mincov0p20"}
roi = sorted(csv.DictReader(open(ROOT + "/roi_definition/rois_DMN_FPN.tsv"), delimiter="\t"),
             key=lambda r: int(r["matrix_position"]))
names = [r["parcel_name"] for r in roi]
networks = [r["network"] for r in roi]
isD = np.array([n == "Default" for n in networks])
isF = np.array([n == "FrontoParietal" for n in networks])
assert isD.sum() == 39 and isF.sum() == 23
sets = list(csv.DictReader(open(ROOT + "/roi_definition/post_xcpd_qc/final_analysis_sets.tsv"), delimiter="\t"))
subs = [r["subject"] for r in sets]
grp = {r["subject"]: r["group"] for r in sets}
primary = {r["subject"]: r["PRIMARY_included"] == "yes" for r in sets}
sens77 = {r["subject"]: r["SENS_excl_3895_3963_included"] == "yes" for r in sets}

def read_num(x):
    try:
        return float(x)
    except ValueError:
        return np.nan

rows_out, check_rows = [], []
z_store = {}
for strat, run in RUNS.items():
    for s in subs:
        d = "%s/%s/xcp_d/sub-%s/func/%s" % (ROOT, run, s, BASE % s)
        ts_rows = list(csv.reader(open(d + "_stat-mean_timeseries.tsv"), delimiter="\t"))
        hdr = ts_rows[0]
        hdr = hdr[1:] if hdr and hdr[0] in ("", "Node") else hdr
        idx = [hdr.index(n) for n in names]
        ts = np.array([[read_num(x) for x in r] for r in ts_rows[1:]], dtype=float)
        X = ts[:, idx]
        outl = [r[0].strip() for r in csv.reader(open(d.rsplit('/', 1)[0] + '/sub-%s_task-rest_run-01_outliers.tsv' % s), delimiter='\t')][1:]
        keep = np.array([o == '0' for o in outl])
        X = X[keep]   # censored volumes removed, as XCP-D does for its correlation matrix
        valid = ~np.isnan(X).any(axis=0)
        R = np.full((62, 62), np.nan)
        vi = np.where(valid)[0]
        if len(vi) > 1:
            R[np.ix_(vi, vi)] = np.corrcoef(X[:, vi], rowvar=False)
        rel = list(csv.reader(open(d + "_stat-pearsoncorrelation_relmat.tsv"), delimiter="\t"))
        rel_names = rel[0][1:]
        rpos = [rel_names.index(n) for n in names]
        Rx = np.array([[read_num(rel[1 + i][1 + j]) for j in rpos] for i in rpos], dtype=float)
        both = ~np.isnan(R) & ~np.isnan(Rx)
        maxdiff = float(np.max(np.abs(R[both] - Rx[both]))) if both.any() else np.nan
        nan_agree = bool(np.array_equal(np.isnan(R), np.isnan(Rx)))
        check_rows.append([strat, s, X.shape[0], int(valid.sum()), "%.2e" % maxdiff, nan_agree])
        Rc = np.clip(R, -0.999999, 0.999999)
        Z = np.arctanh(Rc)
        np.fill_diagonal(Z, np.nan)
        z_store["%s|%s" % (strat, s)] = Z
        blk = Z[np.ix_(isD, isF)]
        dd = Z[np.ix_(isD, isD)][np.triu_indices(39, k=1)]
        ff = Z[np.ix_(isF, isF)][np.triu_indices(23, k=1)]
        blk_r = R[np.ix_(isD, isF)]
        def fmt(a):
            return "%.5f" % np.nanmean(a) if np.isfinite(a).any() else "NA"
        rows_out.append([strat, s, grp[s], "yes" if primary[s] else "no", "yes" if sens77[s] else "no",
                         fmt(blk), int(np.isfinite(blk).sum()), fmt(blk_r),
                         fmt(dd), int(np.isfinite(dd).sum()), fmt(ff), int(np.isfinite(ff).sum())])
        print(strat, s, "valid parcels", int(valid.sum()), "max |R - XCP-D r| %.2e" % maxdiff,
              "NaN pattern agrees", nan_agree, flush=True)

os.makedirs(OUT, exist_ok=True)
with open(OUT + "/coupling_subject_level.tsv", "w", newline="") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["strategy", "subject", "group", "in_primary_N79", "in_sensitivity_N77",
                "DMN_FPN_block_meanZ", "DMN_FPN_pairs_used", "DMN_FPN_block_meanR",
                "intra_DMN_meanZ", "intra_DMN_pairs_used", "intra_FPN_meanZ", "intra_FPN_pairs_used"])
    w.writerows(rows_out)
with open(OUT + "/recomputed_vs_xcpd_check.tsv", "w", newline="") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["strategy", "subject", "timepoints", "valid_parcels", "max_abs_diff_vs_xcpd_r", "nan_pattern_agrees"])
    w.writerows(check_rows)
np.savez_compressed(OUT + "/fisherz_matrices_62parcels.npz", names=np.array(names), networks=np.array(networks),
                    keys=np.array(list(z_store.keys())), **{k.replace("|", "_"): v for k, v in z_store.items()})
print("written", len(rows_out), "subject-strategy rows")
