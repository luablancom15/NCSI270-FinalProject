#!/usr/bin/env python3
"""Post-denoising QC summary for the primary sample (N = 79), read-only.
(1) DVARS vs FD per file, from denoised_qc_parts/ (Spearman, flag > 0.30).
(2) QC-FC: for every pair of the 62 DMN/FPN parcels, Pearson correlation across subjects between the subject's mean FD
    and the subject's Fisher-z connectivity; summary of how many edges show motion-related differences, and whether
    QC-FC depends on inter-parcel distance (parcel centroids from the Gordon333Ext NIfTI, MNI mm).
Writes only inside post_xcpd_qc/qcfc/."""
import csv, os, glob
import numpy as np
from scipy import stats
import nibabel as nib

ROOT = "/hickory/users/l/u/luabm/derivatives"
QC = ROOT + "/roi_definition/post_xcpd_qc"
OUT = QC + "/qcfc"
os.makedirs(OUT, exist_ok=True)
ATLAS = "/proj/grwulab/ACMLab_Skills/brain-mri-preprocess/assets/shared_atlases/atlas-Gordon333Ext/atlas-Gordon333Ext_space-MNI152NLin2009cAsym_res-01_dseg.nii.gz"
ATLAS_TSV = "/proj/grwulab/ACMLab_Skills/brain-mri-preprocess/assets/shared_atlases/atlas-Gordon333Ext/atlas-Gordon333Ext_dseg.tsv"

# ---------- (1) DVARS vs FD ----------
parts = sorted(glob.glob(QC + "/denoised_qc_parts/*.tsv"))
dv = []
for p in parts:
    r = list(csv.DictReader(open(p), delimiter="\t"))[0]
    dv.append(r)
primary = {r["subject"]: r for r in csv.DictReader(open(QC + "/final_analysis_sets.tsv"), delimiter="\t") if r["PRIMARY_included"] == "yes"}
dv_prim = [r for r in dv if r["subject"] in primary]
hard = [r for r in dv_prim if r["hard_status"] != "pass"]
flag_rho = [r for r in dv_prim if r["flag_DVARS_FD_gt_0.30"] == "yes"]
flag_zv = [r for r in dv_prim if r["flag_zero_var_gt_1pct"] == "yes"]
with open(OUT + "/dvars_fd_per_file.tsv", "w", newline="") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["strategy", "subject", "spearman_DVARS_FD", "flag_DVARS_FD_gt_0.30", "zero_var_pct_mask", "flag_zero_var_gt_1pct", "hard_status"])
    for r in sorted(dv_prim, key=lambda r: (r["strategy"], r["subject"])):
        w.writerow([r["strategy"], r["subject"], r["spearman_DVARS_FD"], r["flag_DVARS_FD_gt_0.30"],
                    r["zero_var_pct_mask"], r["flag_zero_var_gt_1pct"], r["hard_status"]])
print("DVARS/FD files in primary sample:", len(dv_prim), "of", 2 * len(primary))
print("hard failures:", len(hard), [(r["strategy"], r["subject"]) for r in hard][:10])
print("DVARS-FD Spearman > 0.30:", len(flag_rho), [(r["strategy"], r["subject"], r["spearman_DVARS_FD"]) for r in flag_rho][:10])
print("zero-variance > 1 %:", len(flag_zv), [(r["strategy"], r["subject"], r["zero_var_pct_mask"]) for r in flag_zv][:10])
rhos = np.array([float(r["spearman_DVARS_FD"]) for r in dv_prim])
print("DVARS-FD Spearman median %.3f (range %.3f to %.3f)" % (np.median(rhos), rhos.min(), rhos.max()))

# ---------- (2) QC-FC ----------
Z = np.load(ROOT + "/roi_definition/coupling/fisherz_matrices_62parcels.npz", allow_pickle=True)
names = [str(x) for x in Z["names"]]
subs = [s for s in primary]
mot = {r["subject"]: r for r in csv.DictReader(open(QC + "/subject_run_motion_censoring.tsv"), delimiter="\t") if r["run"] == "xcpd_36P_mincov0p20"}
fd = np.array([float(mot[s]["mean_FD"]) for s in subs])

# parcel centroids (MNI mm) from the atlas
lab_index = {r["label"]: int(r["index"]) for r in csv.DictReader(open(ATLAS_TSV), delimiter="\t")}
atl = nib.load(ATLAS)
dat = np.asanyarray(atl.dataobj).astype(np.int32)
aff = atl.affine
cent = np.zeros((62, 3))
for i, n in enumerate(names):
    ijk = np.argwhere(dat == lab_index[n])
    cent[i] = nib.affines.apply_affine(aff, ijk).mean(0)
iu = np.triu_indices(62, k=1)
dist = np.sqrt(((cent[:, None, :] - cent[None, :, :]) ** 2).sum(-1))[iu]
net = np.array([str(x) for x in Z["networks"]])
is_block = np.array([(net[a] == "Default" and net[b] == "FrontoParietal") or (net[a] == "FrontoParietal" and net[b] == "Default") for a, b in zip(*iu)])

summ = []
for strat in ["36P", "aCompCor"]:
    Y = np.array([Z["%s_%s" % (strat, s)][iu] for s in subs])     # subjects x edges
    r = np.array([stats.pearsonr(fd, Y[:, e])[0] for e in range(Y.shape[1])])
    p = np.array([stats.pearsonr(fd, Y[:, e])[1] for e in range(Y.shape[1])])
    rho_dist, p_dist = stats.spearmanr(dist, r)
    summ.append([strat, "all 1891 edges", "%.3f" % np.median(np.abs(r)), "%.3f" % np.max(np.abs(r)),
                 int(np.sum(p < 0.05)), "%.3f" % (np.sum(p < 0.05) / len(p)), "%.3f" % rho_dist, "%.3f" % p_dist])
    rb = r[is_block]; pb = p[is_block]
    summ.append([strat, "DMN-FPN block (897 edges)", "%.3f" % np.median(np.abs(rb)), "%.3f" % np.max(np.abs(rb)),
                 int(np.sum(pb < 0.05)), "%.3f" % (np.sum(pb < 0.05) / len(pb)), "", ""])
    with open(OUT + "/qcfc_edges_%s.tsv" % strat, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["parcel_a", "parcel_b", "distance_mm", "is_DMN_FPN_block", "QCFC_r", "p_uncorrected"])
        for e in range(len(r)):
            a, b = iu[0][e], iu[1][e]
            w.writerow([names[a], names[b], "%.1f" % dist[e], int(is_block[e]), "%.4f" % r[e], "%.5f" % p[e]])
    print("%s: median |QC-FC| all edges %.3f; edges p<0.05 uncorrected %d of %d (%.1f%%); DMN-FPN block: median |r| %.3f, p<0.05 %d of 897; Spearman(distance, QC-FC r) = %.3f (p = %.3g)" % (
        strat, np.median(np.abs(r)), np.sum(p < 0.05), len(p), 100 * np.mean(p < 0.05), np.median(np.abs(rb)), np.sum(pb < 0.05), rho_dist, p_dist))

with open(OUT + "/qcfc_summary.tsv", "w", newline="") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["strategy", "edge_set", "median_abs_QCFC_r", "max_abs_QCFC_r", "n_p_lt_0.05_uncorrected", "prop_p_lt_0.05",
                "spearman_distance_vs_QCFC_r", "p_distance"])
    w.writerows(summ)
print("written to", OUT)
