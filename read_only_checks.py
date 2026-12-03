#!/usr/bin/env python3
"""Read-only checks before choosing the coverage threshold. Writes nothing to XCP-D outputs.
(1) excluded subjects per group at each threshold (rule A), (2) subjects with DMN/FPN parcels below
0.35 / 0.20 after removing the six driver parcels, (3) subjects with zero coverage in any parcel."""
import csv, glob, os
from collections import Counter
ROOT = "/hickory/users/l/u/luabm/derivatives"
BASE = "sub-%s_task-rest_run-01_space-MNI152NLin2009cAsym_seg-Gordon333Ext"
rows = list(csv.DictReader(open("dmn_fpn_coverage_per_parcel.tsv"), delimiter="\t"))
subjects = [c for c in rows[0].keys() if c.isdigit() and len(c) == 4]
assert len(subjects) == 90
pt = open("/hickory/users/l/u/luabm/NSCI270 FINAL PROJECT/participants.tsv", encoding="utf-8", errors="replace").read()
pt = pt.replace("\r\n", "\n").replace("\r", "\n")
group = {r["participant_id"].strip()[4:]: r["group"].strip() for r in csv.DictReader(pt.splitlines(), delimiter="\t")}
DRIVERS = {"R_FrontoParietal_170", "R_Default_278", "L_Default_151", "R_Default_279", "L_Default_116", "L_Default_117"}
cov = {r["parcel_name"]: {s: float(r[s]) for s in subjects} for r in rows}

print("== (1) excluded subjects per group, rule A (any DMN/FPN parcel below threshold)")
for t in [0.0001, 0.10, 0.20, 0.25, 0.30, 0.35]:
    bad = set()
    for p in cov:
        for s in subjects:
            if cov[p][s] < t:
                bad.add(s)
    c = Counter(group[s] for s in bad)
    print("threshold %s: total %d | MC %d | EB %d | LB %d" % (
        "> 0" if t < 0.001 else ">= %.2f" % t, len(bad), c.get("MC", 0), c.get("EB", 0), c.get("LB", 0)))

print("\n== (2) after removing the 6 driver parcels (56 DMN/FPN parcels remain)")
rest = [p for p in cov if p not in DRIVERS]
for t in [0.35, 0.20]:
    bad = {}
    for s in subjects:
        below = [p for p in rest if cov[p][s] < t]
        if below:
            bad[s] = below
    print("threshold < %.2f: %d subjects with at least one remaining parcel below" % (t, len(bad)))
    for s, below in sorted(bad.items()):
        print("   sub-%s (%s): %s" % (s, group[s], "; ".join("%s=%.2f" % (p, cov[p][s]) for p in below)))

print("\n== (3) zero coverage")
zero_dmnfpn = {}
for p in cov:
    for s in subjects:
        if cov[p][s] == 0:
            zero_dmnfpn.setdefault(s, []).append(p)
print("DMN/FPN parcels with zero coverage:")
for s in sorted(zero_dmnfpn):
    print("   sub-%s (%s): %s" % (s, group[s], ", ".join(zero_dmnfpn[s])))
# whole-atlas check (all 385 parcels) from the XCP-D coverage files, read-only
allzero = {}
for s in subjects:
    f = "%s/xcpd_36P/xcp_d/sub-%s/func/%s_stat-coverage_bold.tsv" % (ROOT, s, BASE % s)
    rr = list(csv.reader(open(f), delimiter="\t"))[1:]
    z = [r[0] for r in rr if float(r[1]) == 0]
    if z:
        allzero[s] = z
print("whole atlas (385 parcels): subjects with zero-coverage parcels: %d" % len(allzero))
for s in sorted(allzero):
    print("   sub-%s (%s): %d parcels, e.g. %s" % (s, group.get(s, "?"), len(allzero[s]), ", ".join(allzero[s][:6])))
