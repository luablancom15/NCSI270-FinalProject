#!/usr/bin/env python3
"""Per-parcel coverage of the 62 DMN and FPN parcels across all 90 subjects.
Reads only XCP-D coverage files (coverage is identical in both runs; xcpd_36P is used).
Writes roi_definition/dmn_fpn_coverage_per_parcel.tsv. No connectivity values, no group labels."""
import csv, glob, os, statistics
ROOT = "/hickory/users/l/u/luabm/derivatives"
OUT = ROOT + "/roi_definition"
BASE = "sub-%s_task-rest_run-01_space-MNI152NLin2009cAsym_seg-Gordon333Ext"
rois = list(csv.DictReader(open(OUT + "/rois_DMN_FPN.tsv"), delimiter="\t"))
subjects = sorted(os.path.basename(d)[4:] for d in glob.glob(ROOT + "/xcpd_36P/xcp_d/sub-*"))
assert len(subjects) == 90, len(subjects)
cov = {}
for s in subjects:
    f = "%s/xcpd_36P/xcp_d/sub-%s/func/%s_stat-coverage_bold.tsv" % (ROOT, s, BASE % s)
    cov[s] = {r[0]: float(r[1]) for r in list(csv.reader(open(f), delimiter="\t"))[1:]}
with open(OUT + "/dmn_fpn_coverage_per_parcel.tsv", "w") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["parcel_index", "parcel_name", "network", "hemisphere", "min", "median", "max",
                "n_subjects_eq0", "n_lt0.20", "n_lt0.35", "n_lt0.50", "n_lt0.80"] + subjects)
    for r in rois:
        name = r["parcel_name"]
        vals = [cov[s][name] for s in subjects]
        w.writerow([r["parcel_index"], name, r["network"], r["hemisphere"], "%.3f" % min(vals),
                    "%.3f" % statistics.median(vals), "%.3f" % max(vals),
                    sum(v == 0 for v in vals), sum(v < 0.2 for v in vals), sum(v < 0.35 for v in vals),
                    sum(v < 0.5 for v in vals), sum(v < 0.8 for v in vals)] + ["%.3f" % cov[s][name] for s in subjects])
print("parcel | set | hemi | min | median | max | n=0 | <0.20 | <0.35 | <0.50 | <0.80")
for r in rois:
    name = r["parcel_name"]
    vals = [cov[s][name] for s in subjects]
    print("%s | %s | %s | %.2f | %.2f | %.2f | %d | %d | %d | %d | %d" % (
        name, r["parcel_set"], r["hemisphere"], min(vals), statistics.median(vals), max(vals),
        sum(v == 0 for v in vals), sum(v < 0.2 for v in vals), sum(v < 0.35 for v in vals),
        sum(v < 0.5 for v in vals), sum(v < 0.8 for v in vals)))
