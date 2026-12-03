#!/usr/bin/env python3
"""Read-only verification of the min-coverage 0.20 XCP-D runs.
(1) parcels with coverage >= 0.35 in both coverage files keep identical matrix values (0.35 run vs 0.20 run)
(2) n/a pattern in the 0.20 matrices matches coverage < 0.20 (62-parcel set)
(3) final N per group under rule A at 0.20 for the 62 parcels
Writes only roi_definition/verification_mincov0p20.tsv"""
import csv, os, glob
from collections import Counter
ROOT = "/hickory/users/l/u/luabm/derivatives"
OUT = ROOT + "/roi_definition"
BASE = "sub-%s_task-rest_run-01_space-MNI152NLin2009cAsym_seg-Gordon333Ext"
subjects = sorted(os.path.basename(d)[4:] for d in glob.glob(ROOT + "/xcpd_36P_mincov0p20/xcp_d/sub-*"))
assert len(subjects) == 90, len(subjects)
pt = open("/hickory/users/l/u/luabm/NSCI270 FINAL PROJECT/participants.tsv", encoding="utf-8", errors="replace").read()
pt = pt.replace("\r\n", "\n").replace("\r", "\n")
group = {r["participant_id"].strip()[4:]: r["group"].strip() for r in csv.DictReader(pt.splitlines(), delimiter="\t")}
rois = list(csv.DictReader(open(OUT + "/rois_DMN_FPN.tsv"), delimiter="\t"))
dmnfpn = [r["parcel_name"] for r in rois]
atlas_names = None

def rd(p):
    return list(csv.reader(open(p), delimiter="\t"))
def cov_of(run, s):
    rr = rd("%s/%s/xcp_d/sub-%s/func/%s_stat-coverage_bold.tsv" % (ROOT, run, s, BASE % s))[1:]
    return {r[0]: float(r[1]) for r in rr}
def rel_of(run, s):
    rr = rd("%s/%s/xcp_d/sub-%s/func/%s_stat-pearsoncorrelation_relmat.tsv" % (ROOT, run, s, BASE % s))
    names = rr[0][1:]
    return names, {(rr[i][0], names[j]): rr[i][j + 1] for i in range(1, len(rr)) for j in range(len(names))}

summary = []
bad_identity = []
bad_na = []
for run_new, run_old in [("xcpd_36P_mincov0p20", "xcpd_36P"), ("xcpd_acompcor_mincov0p20", "xcpd_acompcor")]:
    n_compared = 0; n_diff = 0
    for s in subjects:
        cn = cov_of(run_new, s); co = cov_of(run_old, s)
        names, rn = rel_of(run_new, s)
        _, ro = rel_of(run_old, s)
        # (1) identity for parcels with coverage >= 0.35 in both runs (coverage is the same, so >= 0.35 here)
        keep = [p for p in names if co[p] >= 0.35 and cn[p] >= 0.35]
        for a in keep:
            for b in keep:
                n_compared += 1
                if rn[(a, b)] != ro[(a, b)]:
                    n_diff += 1
                    if len(bad_identity) < 10: bad_identity.append((run_new, s, a, b, rn[(a, b)], ro[(a, b)]))
        # (2) n/a pattern: parcels with coverage < 0.20 must be n/a in the 0.20 matrix, others numeric
        for p in dmnfpn:
            isna = rn[(p, p)] in ("n/a", "nan", "NaN", "")
            should_na = cn[p] < 0.20
            if isna != should_na and len(bad_na) < 10:
                bad_na.append((run_new, s, p, cn[p], rn[(p, p)]))
    summary.append(("identity check (%s)" % run_new, n_compared, n_diff))
print("== (1) identity of values for parcels >= 0.35 between 0.35 and 0.20 runs")
for lab, n, d in summary:
    print("%s: %d cell comparisons, %d differences" % (lab, n, d))
if bad_identity:
    print("first differences:", bad_identity[:5])
print("== (2) n/a pattern vs coverage<0.20 for the 62 DMN/FPN parcels: mismatches =", len(bad_na), bad_na[:5])

print("== (3) final N, rule A at 0.20, 62 parcels (from the 0.20 run coverage)")
excl = {}
for s in subjects:
    cn = cov_of("xcpd_36P_mincov0p20", s)
    below = [p for p in dmnfpn if cn[p] < 0.20]
    if below:
        excl[s] = below
c = Counter(group[s] for s in subjects if s not in excl)
print("excluded:", len(excl), {s: group[s] for s in excl})
print("N = %d | MC %d | EB %d | LB %d" % (len(subjects) - len(excl), c.get("MC", 0), c.get("EB", 0), c.get("LB", 0)))
with open(OUT + "/verification_mincov0p20.tsv", "w") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["check", "detail"])
    for lab, n, d in summary:
        w.writerow([lab, "%d comparisons, %d differences" % (n, d)])
    w.writerow(["n/a pattern mismatches (62 parcels)", len(bad_na)])
    w.writerow(["final N (rule A, 0.20, 62 parcels)", "%d (MC %d, EB %d, LB %d)" % (len(subjects) - len(excl), c.get("MC",0), c.get("EB",0), c.get("LB",0))])
    for s in excl:
        w.writerow(["excluded sub-%s (%s)" % (s, group[s]), ";".join("%s=%.2f" % (p, cov_of("xcpd_36P_mincov0p20", s)[p]) for p in excl[s])])
