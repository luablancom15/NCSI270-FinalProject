#!/usr/bin/env python3
"""Final analysis sets (read-only on XCP-D outputs). Writes only inside roi_definition/post_xcpd_qc/.
PRIMARY: 62 DMN/FPN parcels, coverage >= 0.20 (rule A: exclude subject if any of the 62 is below 0.20),
         AND exclude subjects with > 50 % of volumes censored (xcpd_36P_mincov0p20 run).
SENSITIVITY: same as PRIMARY without the censoring criterion (N = 81).
Group labels are used only to report counts, not in any analysis."""
import csv, glob, os
from collections import Counter
ROOT = "/hickory/users/l/u/luabm/derivatives"
OUT = ROOT + "/roi_definition/post_xcpd_qc"
BASE = "sub-%s_task-rest_run-01_space-MNI152NLin2009cAsym_seg-Gordon333Ext"
CENS_LIMIT = 50.0
COV_LIMIT = 0.20
run = "xcpd_36P_mincov0p20"

subjects = sorted(os.path.basename(d)[4:] for d in glob.glob(ROOT + "/roi_definition/../xcpd_36P_mincov0p20/xcp_d/sub-*"))
assert len(subjects) == 90, len(subjects)
pt = open("/hickory/users/l/u/luabm/NSCI270 FINAL PROJECT/participants.tsv", encoding="utf-8", errors="replace").read()
pt = pt.replace("\r\n", "\n").replace("\r", "\n")
group = {r["participant_id"].strip()[4:]: r["group"].strip() for r in csv.DictReader(pt.splitlines(), delimiter="\t")}
dmnfpn = [r["parcel_name"] for r in csv.DictReader(open(ROOT + "/roi_definition/rois_DMN_FPN.tsv"), delimiter="\t")]
assert len(dmnfpn) == 62

cens = {r["subject"]: float(r["pct_censored"]) for r in csv.DictReader(open(OUT + "/subject_run_motion_censoring.tsv"), delimiter="\t")
        if r["run"] == run}

rows = []
for s in subjects:
    cv = {r[0]: float(r[1]) for r in list(csv.reader(open("%s/%s/xcp_d/sub-%s/func/%s_stat-coverage_bold.tsv" % (ROOT, run, s, BASE % s)), delimiter="\t"))[1:]}
    low = [p for p in dmnfpn if cv[p] < COV_LIMIT]
    c = cens[s]
    cov_ok = not low
    cens_ok = c <= CENS_LIMIT
    rows.append([s, group.get(s, "?"), "yes" if cov_ok else "no", ";".join("%s=%.2f" % (p, cv[p]) for p in low),
                 round(c, 1), "yes" if cens_ok else "no",
                 "yes" if (cov_ok and cens_ok) else "no",   # PRIMARY
                 "yes" if cov_ok else "no"])                # SENSITIVITY (N=81)

with open(OUT + "/final_analysis_sets.tsv", "w") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["subject", "group", "coverage_ok_0.20_62parcels", "parcels_below_0.20", "pct_censored",
                "censoring_ok_le50", "PRIMARY_included", "SENSITIVITY_included"])
    w.writerows(rows)

prim = [r for r in rows if r[6] == "yes"]
sens = [r for r in rows if r[7] == "yes"]
cp = Counter(r[1] for r in prim); cs = Counter(r[1] for r in sens)
print("PRIMARY (0.20, 62 parcels, censoring <= 50 %%): N = %d | MC %d | EB %d | LB %d" % (len(prim), cp["MC"], cp["EB"], cp["LB"]))
print("SENSITIVITY (0.20, 62 parcels, no censoring rule): N = %d | MC %d | EB %d | LB %d" % (len(sens), cs["MC"], cs["EB"], cs["LB"]))
print("removed by censoring rule (vs sensitivity):", [(r[0], r[1], r[4]) for r in rows if r[7] == "yes" and r[6] == "no"])
print("coverage excluded (rule A, 0.20):", [(r[0], r[1]) for r in rows if r[2] == "no"])
