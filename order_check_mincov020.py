#!/usr/bin/env python3
"""Read-only: row/column name order of the 0.20 outputs (matrix, coverage, mean timeseries) vs atlas order."""
import csv, glob, os
ROOT = "/hickory/users/l/u/luabm/derivatives"
BASE = "sub-%s_task-rest_run-01_space-MNI152NLin2009cAsym_seg-Gordon333Ext"
atlas = [r["parcel_name"] for r in csv.DictReader(open(ROOT + "/roi_definition/atlas_parcel_inventory.tsv"), delimiter="\t")]
atlas = [r["parcel_name"] for r in sorted(csv.DictReader(open(ROOT + "/roi_definition/atlas_parcel_inventory.tsv"), delimiter="\t"), key=lambda r: int(r["matrix_position"]))]
assert len(atlas) == 385
res = []
for run in ["xcpd_36P_mincov0p20", "xcpd_acompcor_mincov0p20"]:
    subs = sorted(os.path.basename(d)[4:] for d in glob.glob("%s/%s/xcp_d/sub-*" % (ROOT, run)))
    bad = []
    for s in subs:
        d = "%s/%s/xcp_d/sub-%s/func/%s" % (ROOT, run, s, BASE % s)
        rel = list(csv.reader(open(d + "_stat-pearsoncorrelation_relmat.tsv"), delimiter="\t"))
        hdr = rel[0][1:]; rows = [r[0] for r in rel[1:]]
        cov = [r[0] for r in list(csv.reader(open(d + "_stat-coverage_bold.tsv"), delimiter="\t"))[1:]]
        ts = list(csv.reader(open(d + "_stat-mean_timeseries.tsv"), delimiter="\t"))[0]
        ts = ts[1:] if ts and ts[0] in ("", "Node") else ts
        ok = (hdr == atlas and rows == atlas and cov == atlas and ts == atlas and len(rel) == 386)
        if not ok:
            bad.append(s)
    res.append((run, len(subs), len(bad), bad))
    print("%s: subjects=%d | subjects with any order mismatch=%d %s" % (run, len(subs), len(bad), bad[:5]))
with open("order_check_mincov0p20.tsv", "w", newline="") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["run", "subjects_checked", "subjects_with_mismatch", "examples"])
    for r in res:
        w.writerow([r[0], r[1], r[2], ";".join(r[3][:5])])
