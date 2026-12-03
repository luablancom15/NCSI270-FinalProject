#!/usr/bin/env python3
"""Read-only. Builds (a) per-subject zero-coverage list, (b) location of the six driver parcels,
(c) primary (56 parcels, rule A, 0.35) and sensitivity (62 parcels, rule A, 0.35) subject sets.
Reads XCP-D coverage files, the atlas, the Harvard-Oxford TemplateFlow atlas and participants.tsv.
Writes only inside roi_definition/."""
import csv, glob, os, re
from collections import Counter
import numpy as np, nibabel as nib
from nilearn.image import resample_to_img

ROOT = "/hickory/users/l/u/luabm/derivatives"
OUT = ROOT + "/roi_definition"
ATLAS_NII = "/proj/grwulab/ACMLab_Skills/brain-mri-preprocess/assets/shared_atlases/atlas-Gordon333Ext/atlas-Gordon333Ext_space-MNI152NLin2009cAsym_res-01_dseg.nii.gz"
TF = "/proj/grwulab/templateflow/tpl-MNI152NLin2009cAsym"
BASE = "sub-%s_task-rest_run-01_space-MNI152NLin2009cAsym_seg-Gordon333Ext"
DRIVERS = ["R_FrontoParietal_170", "R_Default_278", "L_Default_151", "R_Default_279", "L_Default_116", "L_Default_117"]
THR = 0.35

pt = open("/hickory/users/l/u/luabm/NSCI270 FINAL PROJECT/participants.tsv", encoding="utf-8", errors="replace").read()
pt = pt.replace("\r\n", "\n").replace("\r", "\n")
group = {r["participant_id"].strip()[4:]: r["group"].strip() for r in csv.DictReader(pt.splitlines(), delimiter="\t")}

rois = list(csv.DictReader(open(OUT + "/rois_DMN_FPN.tsv"), delimiter="\t"))
roi_names = [r["parcel_name"] for r in rois]
cov_rows = list(csv.DictReader(open(OUT + "/dmn_fpn_coverage_per_parcel.tsv"), delimiter="\t"))
subjects = [c for c in cov_rows[0].keys() if c.isdigit() and len(c) == 4]
assert len(subjects) == 90
cov = {r["parcel_name"]: {s: float(r[s]) for s in subjects} for r in cov_rows}

# (a) whole-atlas zero coverage per subject
zero_atlas = {}
for s in subjects:
    f = "%s/xcpd_36P/xcp_d/sub-%s/func/%s_stat-coverage_bold.tsv" % (ROOT, s, BASE % s)
    zero_atlas[s] = [r[0] for r in list(csv.reader(open(f), delimiter="\t"))[1:] if float(r[1]) == 0]
with open(OUT + "/zero_coverage_per_subject.tsv", "w") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["subject", "group", "n_zero_atlas_parcels", "zero_atlas_parcels",
                "n_zero_DMN_FPN_parcels", "zero_DMN_FPN_parcels"])
    for s in subjects:
        zd = [p for p in roi_names if cov[p][s] == 0]
        w.writerow([s, group.get(s, "?"), len(zero_atlas[s]), ";".join(zero_atlas[s]), len(zd), ";".join(zd)])
print("(a) zero_coverage_per_subject.tsv written; subjects with >=1 zero atlas parcel:",
      sum(1 for s in subjects if zero_atlas[s]), "; subjects with none:",
      [s for s in subjects if not zero_atlas[s]])

# (c) subject sets
primary = [p for p in roi_names if p not in DRIVERS]
assert len(primary) == 56
def below(parcels, s):
    return [p for p in parcels if cov[p][s] < THR]
rows_out = []
for s in subjects:
    bp = below(primary, s); bs = below(roi_names, s)
    rows_out.append([s, group.get(s, "?"),
                     "no" if bp else "yes", ";".join("%s=%.2f" % (p, cov[p][s]) for p in bp),
                     "no" if bs else "yes", ";".join("%s=%.2f" % (p, cov[p][s]) for p in bs)])
with open(OUT + "/subject_inclusion.tsv", "w") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["subject", "group", "primary_56parcels_included", "primary_reason_below_0.35",
                "sensitivity_62parcels_included", "sensitivity_reason_below_0.35"])
    w.writerows(rows_out)
with open(OUT + "/rois_primary_56.tsv", "w") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["parcel_index", "parcel_name", "network", "hemisphere", "matrix_position", "tissue_class", "parcel_set"])
    for r in rois:
        if r["parcel_name"] not in DRIVERS:
            w.writerow([r["parcel_index"], r["parcel_name"], r["network"], r["hemisphere"],
                        r["matrix_position"], r["tissue_class"], r["parcel_set"]])
for label, col in [("primary (56 parcels)", 2), ("sensitivity (62 parcels)", 4)]:
    inc = [r for r in rows_out if r[col] == "yes"]
    c = Counter(r[1] for r in inc)
    print("(c) %s: N = %d | MC %d | EB %d | LB %d" % (label, len(inc), c.get("MC", 0), c.get("EB", 0), c.get("LB", 0)))
    print("    excluded:", [r[0] + " (" + r[1] + ")" for r in rows_out if r[col] == "no"])

# (b) location of the six driver parcels
gimg = nib.load(ATLAS_NII)
gdat = np.asanyarray(gimg.dataobj).astype(np.int64)
ho_files = ["/nas/longleaf/rhel9/apps/fsl/6.0.7/fsl/data/atlases/HarvardOxford/HarvardOxford-cort-maxprob-thr25-1mm.nii.gz"]
ho_tsv = ["/nas/longleaf/rhel9/apps/fsl/6.0.7/fsl/data/atlases/HarvardOxford-Cortical.xml"]
print("HO files:", ho_files, "| HO label files:", ho_tsv)
hdat = None
if ho_files:
    himg = nib.load(ho_files[0])
    if himg.shape != gimg.shape or not np.allclose(himg.affine, gimg.affine, atol=1e-3):
        himg = resample_to_img(himg, gimg, interpolation="nearest")
    hdat = np.asanyarray(himg.dataobj).astype(np.int64)
names = {}
for tf in ho_tsv:
    if tf.endswith(".xml"):
        xml = open(tf, encoding="utf-8", errors="replace").read()
        names = {int(i) + 1: n.strip() for i, n in re.findall(r'<label index="(\d+)"[^>]*>([^<]*)</label>', xml)}
        break
    if tf.endswith(".tsv"):
        rr = list(csv.DictReader(open(tf), delimiter="\t"))
        keys = list(rr[0].keys())
        ik = [k for k in keys if "index" in k.lower()][0] if any("index" in k.lower() for k in keys) else keys[0]
        nk = [k for k in keys if "name" in k.lower() or "label" in k.lower()]
        nk = nk[0] if nk else keys[1]
        names = {int(float(r[ik])): r[nk] for r in rr}
        break
print("HO label names loaded:", len(names), "| sample:", list(names.items())[:3])
loc_rows = []
for r in rois:
    if r["parcel_name"] not in DRIVERS:
        continue
    idx = int(r["parcel_index"])
    mask = gdat == idx
    n = int(mask.sum())
    ijk = np.argwhere(mask)
    mni = nib.affines.apply_affine(gimg.affine, ijk).mean(0)
    cnt = Counter(hdat[mask].tolist()) if hdat is not None else Counter()
    top = [(k, v) for k, v in cnt.most_common() if k != 0][:2]
    unl = cnt.get(0, 0) / n if n else 0
    def nm(k):
        return names.get(k, "label %d" % k)
    loc_rows.append([r["parcel_name"], r["network"], r["hemisphere"], idx, n,
                     "%.0f" % mni[0], "%.0f" % mni[1], "%.0f" % mni[2],
                     nm(top[0][0]) if top else "none", "%.0f%%" % (100 * top[0][1] / n) if top else "",
                     nm(top[1][0]) if len(top) > 1 else "", "%.0f%%" % (100 * top[1][1] / n) if len(top) > 1 else "",
                     "%.0f%%" % (100 * unl)])
with open(OUT + "/driver_parcels_location.tsv", "w") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["parcel_name", "network", "hemisphere", "parcel_index", "n_voxels_1mm",
                "mni_x", "mni_y", "mni_z", "harvard_oxford_top", "top_share", "harvard_oxford_second",
                "second_share", "share_unlabelled_by_HO"])
    w.writerows(loc_rows)
for r in loc_rows:
    print(r)
