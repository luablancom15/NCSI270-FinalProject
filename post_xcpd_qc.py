#!/usr/bin/env python3
"""Read-only post-XCP-D QC. Reads XCP-D outputs (motion, outliers, design, correlation matrices, coverage),
original BIDS bold JSON (for TR) and participants.tsv (group, used only for summaries of QC, not for analysis).
Writes only inside roi_definition/post_xcpd_qc/. Computes no coupling values."""
import csv, glob, os, json, math, statistics
from collections import Counter, defaultdict
ROOT = "/hickory/users/l/u/luabm/derivatives"
BIDS = "/hickory/users/l/u/luabm/bids_fmriprep"
OUT = ROOT + "/roi_definition/post_xcpd_qc"
BASE = "sub-%s_task-rest_run-01_"
SPACE = "space-MNI152NLin2009cAsym_seg-Gordon333Ext"
RUNS = ["xcpd_36P_mincov0p20", "xcpd_acompcor_mincov0p20", "xcpd_36P", "xcpd_acompcor"]
MIN_TIME = 240.0
FD_THR = 0.3
subjects = sorted(os.path.basename(d)[4:] for d in glob.glob(BIDS + "/sub-*"))
assert len(subjects) == 90
pt = open("/hickory/users/l/u/luabm/NSCI270 FINAL PROJECT/participants.tsv", encoding="utf-8", errors="replace").read()
pt = pt.replace("\r\n", "\n").replace("\r", "\n")
group = {r["participant_id"].strip()[4:]: r["group"].strip() for r in csv.DictReader(pt.splitlines(), delimiter="\t")}

def tr_of(s):
    j = glob.glob("%s/sub-%s/func/*bold.json" % (BIDS, s))[0]
    return float(json.load(open(j))["RepetitionTime"])

rows = []
mat_rows = []
for s in subjects:
    tr = tr_of(s)
    for run in RUNS:
        d = "%s/%s/xcp_d/sub-%s/func" % (ROOT, run, s)
        p = d + "/" + BASE % s
        out = [r[0] for r in csv.reader(open(p + "outliers.tsv"), delimiter="\t")][1:]
        mot = list(csv.DictReader(open(p + "motion.tsv"), delimiter="\t"))
        fd = [float(r["framewise_displacement"]) for r in mot if r["framewise_displacement"] not in ("", "n/a")]
        n_vol = len(out)
        n_cens = sum(1 for v in out if v.strip() == "1")
        n_ret = n_vol - n_cens
        ret_s = n_ret * tr
        fd_cens = [f for f, o in zip(fd, out) if o.strip() == "0" and f >= 0]
        rows.append([run, s, group.get(s, "?"), n_vol, n_cens, round(100.0 * n_cens / n_vol, 1), n_ret,
                     round(ret_s, 1), "yes" if ret_s < MIN_TIME else "no", round(statistics.mean(fd), 3),
                     round(max(fd), 3), tr])
    # matrix checks (per subject, per run)
    for run in RUNS:
        p = "%s/%s/xcp_d/sub-%s/func/%s" % (ROOT, run, s, BASE % s + SPACE + "_stat-pearsoncorrelation_relmat.tsv")
        rr = list(csv.reader(open(p), delimiter="\t"))
        names = rr[0][1:]
        M = [r[1:] for r in rr[1:]]
        n = len(names)
        def val(x):
            try:
                return float(x)
            except ValueError:
                return None
        V = [[val(x) for x in row] for row in M]
        diag_bad = sum(1 for i in range(n) if V[i][i] is not None and abs(V[i][i] - 1.0) > 1e-4)
        diag_na = sum(1 for i in range(n) if V[i][i] is None)
        asym = 0; asym_max = 0.0
        for i in range(n):
            for j in range(i + 1, n):
                a, b = V[i][j], V[j][i]
                if a is None or b is None:
                    if (a is None) != (b is None): asym += 1
                    continue
                dlt = abs(a - b)
                asym_max = max(asym_max, dlt)
                if dlt > 1e-6: asym += 1
        vals = [x for row in V for x in row if x is not None]
        na_cells = sum(1 for row in V for x in row if x is None)
        out_of_range = sum(1 for x in vals if abs(x) > 1.0 + 1e-6)
        dmn = [i for i, nm in enumerate(names) if rr and nm in DMN_NAMES] if False else None
        mat_rows.append([run, s, n, diag_bad, diag_na, asym, round(asym_max, 9), out_of_range,
                         round(min(vals), 4), round(max(vals), 4), na_cells])

with open(OUT + "/subject_run_motion_censoring.tsv", "w") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["run", "subject", "group", "n_volumes", "n_censored_FD_gt_0.3", "pct_censored",
                "n_retained", "retained_seconds", "below_240s", "mean_FD", "max_FD", "TR"])
    w.writerows(rows)
with open(OUT + "/subject_run_matrix_checks.tsv", "w") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["run", "subject", "n_parcels", "diag_not_1", "diag_na", "asymmetric_pairs", "max_asym_diff",
                "values_abs_gt_1", "min_value", "max_value", "na_cells"])
    w.writerows(mat_rows)

# coverage consistency: n/a diagonal must equal parcels with coverage below the run threshold
THR = {"xcpd_36P_mincov0p20": 0.20, "xcpd_acompcor_mincov0p20": 0.20, "xcpd_36P": 0.35, "xcpd_acompcor": 0.35}
cons = []
for run in RUNS:
    bad = []
    for s in subjects:
        cv = {r[0]: float(r[1]) for r in list(csv.reader(open("%s/%s/xcp_d/sub-%s/func/%s" % (ROOT, run, s, BASE % s + SPACE + "_stat-coverage_bold.tsv")), delimiter="\t"))[1:]}
        rr = list(csv.reader(open("%s/%s/xcp_d/sub-%s/func/%s" % (ROOT, run, s, BASE % s + SPACE + "_stat-pearsoncorrelation_relmat.tsv")), delimiter="\t"))
        names = rr[0][1:]
        na_diag = [names[i] for i in range(len(names)) if rr[i + 1][i + 1] in ("n/a", "nan", "NaN", "")]
        exp = [p for p in names if cv[p] < THR[run]]
        if sorted(na_diag) != sorted(exp):
            bad.append(s)
    cons.append((run, len(bad), bad[:5]))
with open(OUT + "/coverage_na_consistency.tsv", "w") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["run", "subjects_where_na_pattern_differs_from_coverage_threshold", "examples"])
    w.writerows(cons)
print("== n/a diagonal vs coverage threshold (all 385 parcels)")
for c in cons:
    print(c)

# summaries
print("== Motion and censoring per run (90 subjects each)")
for run in RUNS:
    rr = [r for r in rows if r[0] == run]
    cens = [r[5] for r in rr]; ret = [r[7] for r in rr]; fdm = [r[9] for r in rr]
    below = [r[1] for r in rr if r[8] == "yes"]
    print("%s: pct censored mean %.2f (median %.2f, min %.2f, max %.2f) | retained s min %.0f median %.0f | mean FD median %.3f max %.3f | below 240 s: %d %s" % (
        run, statistics.mean(cens), statistics.median(cens), min(cens), max(cens), min(ret), statistics.median(ret),
        statistics.median(fdm), max(fdm), len(below), below))
print("\nTop 10 subjects by pct censored (36P 0.20 run):")
top = sorted([r for r in rows if r[0] == "xcpd_36P_mincov0p20"], key=lambda r: -r[5])[:10]
for r in top:
    print("  sub-%s (%s): censored %.1f%%, retained %.0f s, mean FD %.3f" % (r[1], r[2], r[5], r[7], r[9]))

print("\n== Identity of censoring between 36P and aCompCor (same motion, should match)")
for a, b in [("xcpd_36P_mincov0p20", "xcpd_acompcor_mincov0p20"), ("xcpd_36P", "xcpd_acompcor")]:
    da = {r[1]: r[4] for r in rows if r[0] == a}; db = {r[1]: r[4] for r in rows if r[0] == b}
    diff = [s for s in subjects if da[s] != db[s]]
    print("%s vs %s: subjects with different censored counts: %d %s" % (a, b, len(diff), diff[:5]))

print("\n== Matrix checks, all runs")
for run in RUNS:
    mr = [r for r in mat_rows if r[0] == run]
    print("%s: parcels=%s | diag!=1: %d | diag n/a: %d | asymmetric pairs: %d (max diff %.1e) | |r|>1: %d | na cells total: %d | min %.3f max %.3f" % (
        run, Counter(r[2] for r in mr), sum(r[3] for r in mr), sum(r[4] for r in mr), sum(r[5] for r in mr),
        max(r[6] for r in mr), sum(r[7] for r in mr), sum(r[10] for r in mr), min(r[8] for r in mr), max(r[9] for r in mr)))
