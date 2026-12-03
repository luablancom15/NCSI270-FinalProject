#!/usr/bin/env python3
"""Read-only: is DMN/FPN parcel coverage different between groups? Coverage is a property of the BOLD mask,
identical across runs; the 0.20 run coverage files are used. Group labels only for this confounding check."""
import csv, glob, os
import numpy as np
from collections import defaultdict, Counter
from scipy import stats
ROOT = "/hickory/users/l/u/luabm/derivatives"
BASE = "sub-%s_task-rest_run-01_space-MNI152NLin2009cAsym_seg-Gordon333Ext"
run = "xcpd_36P_mincov0p20"
roi = list(csv.DictReader(open(ROOT + "/roi_definition/rois_DMN_FPN.tsv"), delimiter="\t"))
sets = {r["subject"]: r for r in csv.DictReader(open("final_analysis_sets.tsv"), delimiter="\t")}
subs = sorted(sets.keys())
dmn = [r["parcel_name"] for r in roi if r["parcel_set"] == "DMN"]
fpn = [r["parcel_name"] for r in roi if r["parcel_set"] == "FPN"]
rec = {}
for s in subs:
    cv = {r[0]: float(r[1]) for r in list(csv.reader(open("%s/%s/xcp_d/sub-%s/func/%s_stat-coverage_bold.tsv" % (ROOT, run, s, BASE % s)), delimiter="\t"))[1:]}
    rec[s] = dict(group=sets[s]["group"],
                  all62=np.mean([cv[p] for p in dmn + fpn]),
                  dmn=np.mean([cv[p] for p in dmn]), fpn=np.mean([cv[p] for p in fpn]),
                  n_lt020=sum(cv[p] < 0.20 for p in dmn + fpn), n_lt035=sum(cv[p] < 0.35 for p in dmn + fpn))
def by(filter_fn, label):
    print("== %s" % label)
    grp = defaultdict(list)
    for s in subs:
        if filter_fn(s):
            grp[rec[s]["group"]].append(s)
    for metric in ["all62", "dmn", "fpn", "n_lt020", "n_lt035"]:
        g = {k: [rec[s][metric] for s in v] for k, v in grp.items()}
        if all(len(set(v)) == 1 for v in g.values()) and len(set(sum(g.values(), []))) == 1:
            p = float("nan")
        else:
            H, p = stats.kruskal(*g.values())
        desc = "; ".join("%s median %.3f (IQR %.3f–%.3f) n=%d" % (k, np.median(v), np.percentile(v, 25), np.percentile(v, 75), len(v)) for k, v in sorted(g.items()))
        print("  %s: %s | KW p=%.3f" % (metric, desc, p))
by(lambda s: True, "ALL 90")
by(lambda s: sets[s]["PRIMARY_included"] == "yes", "PRIMARY N=79")
# exclusion by coverage rule (0.20, 62 parcels, rule A) per group
excl = Counter(); tot = Counter()
for s in subs:
    tot[rec[s]["group"]] += 1
    if rec[s]["n_lt020"] > 0:
        excl[rec[s]["group"]] += 1
print("== coverage rule exclusions (0.20, rule A, 62 parcels)")
for g in ["MC", "EB", "LB"]:
    print("  %s: %d of %d excluded (%.1f%%)" % (g, excl[g], tot[g], 100.0 * excl[g] / tot[g]))
table = np.array([[excl[g], tot[g] - excl[g]] for g in ["MC", "EB", "LB"]])
chi2, p, dof, exp = stats.chi2_contingency(table)
print("  chi-square 3x2 p=%.4f (min expected count %.2f; treat with caution)" % (p, exp.min()))
fe = stats.fisher_exact([[excl["LB"], tot["LB"] - excl["LB"]], [excl["MC"] + excl["EB"], tot["MC"] + tot["EB"] - excl["MC"] - excl["EB"]]])
print("  LB vs MC+EB Fisher exact p=%.4f (OR %.2f)" % (fe[1], fe[0]))
