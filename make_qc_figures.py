#!/usr/bin/env python3
"""QC figures requested: motion by group, retained volumes by group, Dice vs anatomical coverage, coregistration copies,
mean coverage map with the six driver parcels, parcel x subject coverage heatmap with 0.20 / 0.35 boundaries,
and exclusions by coverage threshold and group. Read-only on pipeline outputs; writes only inside qc_figures/."""
import csv, os, shutil
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm
import nibabel as nib
from nilearn import plotting

ROOT = "/hickory/users/l/u/luabm/derivatives"
OUT = ROOT + "/qc_figures"
os.makedirs(OUT, exist_ok=True)
GROUPS = ["MC", "EB", "LB"]
GCOL = {"MC": "#4C72B0", "EB": "#55A868", "LB": "#C44E52"}
BASE = "sub-%s_task-rest_run-01_space-MNI152NLin2009cAsym_seg-Gordon333Ext"
DRIVERS = ["R_FrontoParietal_170", "R_Default_278", "L_Default_151", "R_Default_279", "L_Default_116", "L_Default_117"]
ATLAS = "/proj/grwulab/ACMLab_Skills/brain-mri-preprocess/assets/shared_atlases/atlas-Gordon333Ext/atlas-Gordon333Ext_space-MNI152NLin2009cAsym_res-01_dseg.nii.gz"
ATLAS_TSV = "/proj/grwulab/ACMLab_Skills/brain-mri-preprocess/assets/shared_atlases/atlas-Gordon333Ext/atlas-Gordon333Ext_dseg.tsv"
TEMPLATE = "/proj/grwulab/templateflow/tpl-MNI152NLin2009cAsym/tpl-MNI152NLin2009cAsym_res-01_T1w.nii.gz"

sets = list(csv.DictReader(open(ROOT + "/roi_definition/post_xcpd_qc/final_analysis_sets.tsv"), delimiter="\t"))
grp = {r["subject"]: r["group"] for r in sets}
prim = {r["subject"]: r["PRIMARY_included"] == "yes" for r in sets}
subs_all = sorted(grp.keys())

# ---------- 1 and 2: motion and retained volumes by group ----------
mot = {r["subject"]: r for r in csv.DictReader(open(ROOT + "/roi_definition/post_xcpd_qc/subject_run_motion_censoring.tsv"), delimiter="\t")
       if r["run"] == "xcpd_36P_mincov0p20"}

def group_vals(key, primary_only):
    return {g: [float(mot[s][key]) for s in subs_all if grp[s] == g and (prim[s] or not primary_only)] for g in GROUPS}

def box_violin(ax, data, ylabel, title, fmt="%.2f"):
    pos = [1, 2, 3]
    vp = ax.violinplot([data[g] for g in GROUPS], positions=pos, widths=0.8, showextrema=False)
    for body, g in zip(vp["bodies"], GROUPS):
        body.set_facecolor(GCOL[g]); body.set_alpha(0.25)
    ax.boxplot([data[g] for g in GROUPS], positions=pos, widths=0.22, showfliers=False)
    rng = np.random.default_rng(1)
    top = max(max(v) for v in data.values())
    ax.set_ylim(0, top * 1.3)
    for p, g in zip(pos, GROUPS):
        v = data[g]
        ax.scatter(p + rng.uniform(-0.08, 0.08, len(v)), v, s=14, color=GCOL[g], edgecolor="black", linewidth=0.3, zorder=3)
        ax.text(p, top * 1.02, "n=%d\nmedian %s" % (len(v), fmt % np.median(v)), ha="center", va="bottom", fontsize=8)
    ax.set_xticks(pos); ax.set_xticklabels(GROUPS)
    ax.set_ylabel(ylabel); ax.set_title(title, fontsize=10)
    ax.spines[["top", "right"]].set_visible(False)

fig, axes = plt.subplots(1, 2, figsize=(11, 5.2), dpi=150)
for ax, po, t in [(axes[0], True, "Primary sample (N = 79)"), (axes[1], False, "All 90 subjects")]:
    box_violin(ax, group_vals("mean_FD", po), "Mean framewise displacement (mm)", t, fmt="%.3f")
fig.suptitle("Mean FD by group (motion as a possible confound; 36P run, identical motion in all runs)")
fig.tight_layout(); fig.savefig(OUT + "/fig1_mean_FD_by_group.png"); plt.close(fig)

fig, axes = plt.subplots(1, 2, figsize=(11, 5.2), dpi=150)
for ax, po, t in [(axes[0], True, "Primary sample (N = 79)"), (axes[1], False, "All 90 subjects")]:
    box_violin(ax, group_vals("n_retained", po), "Volumes retained after censoring (count)", t, fmt="%.0f")
fig.suptitle("Volumes remaining after scrubbing (FD > 0.3 mm), by group")
fig.tight_layout(); fig.savefig(OUT + "/fig2_retained_volumes_by_group.png"); plt.close(fig)

# ---------- 3: Dice vs anatomical coverage ----------
qc = list(csv.DictReader(open(ROOT + "/fmriprep_space_qc.tsv"), delimiter="\t"))
fig, ax = plt.subplots(figsize=(7, 5.5), dpi=150)
for st, c, lab in [("PASS", "#4C72B0", "PASS"), ("WARN", "#DD8452", "WARN (kept, flagged)")]:
    sel = [r for r in qc if r["status"] == st]
    ax.scatter([float(r["anat_coverage"]) for r in sel], [float(r["dice"]) for r in sel], s=36, c=c,
               edgecolor="black", linewidth=0.4, label="%s (n=%d)" % (lab, len(sel)))
for r in qc:
    if r["status"] == "WARN" and float(r["anat_coverage"]) < 0.81:
        ax.annotate(r["subject"].replace("sub-", ""), (float(r["anat_coverage"]), float(r["dice"])), xytext=(5, 4), textcoords="offset points", fontsize=8)
ax.set_xlabel("Anatomical coverage (fraction of anatomical mask covered by functional mask)")
ax.set_ylabel("Dice coefficient (functional vs anatomical mask)")
ax.set_title("Spatial coverage QC, 90 subjects (fMRIPrep, MNI152NLin2009cAsym res-2)", fontsize=10)
ax.legend(frameon=False, fontsize=9)
ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout(); fig.savefig(OUT + "/fig3_dice_vs_anatomical_coverage.png"); plt.close(fig)

# ---------- 4: coregistration figures for the four low-coverage subjects (copies) ----------
os.makedirs(OUT + "/fig4_coregistration_low_coverage", exist_ok=True)
for s in ["3962", "3914", "3861", "3946"]:
    shutil.copy(ROOT + "/coverage_qc_figures/sub-%s_task-rest_run-01_desc-coreg_bold.svg" % s,
                OUT + "/fig4_coregistration_low_coverage/")

# ---------- coverage per parcel and subject ----------
cov = {}
for s in subs_all:
    rows = list(csv.reader(open("%s/xcpd_36P/xcp_d/sub-%s/func/%s_stat-coverage_bold.tsv" % (ROOT, s, BASE % s)), delimiter="\t"))[1:]
    cov[s] = {r[0]: float(r[1]) for r in rows}
names385 = list(cov[subs_all[0]].keys())
mean_cov = {p: float(np.mean([cov[s][p] for s in subs_all])) for p in names385}

# ---------- 5: mean coverage map with six drivers highlighted ----------
atl = nib.load(ATLAS)
dat = np.asanyarray(atl.dataobj).astype(np.int32)
lab_index = {r["label"]: int(r["index"]) for r in csv.DictReader(open(ATLAS_TSV), delimiter="\t")}
lookup = np.zeros(dat.max() + 1, dtype=np.float32)
for name, idx in lab_index.items():
    if idx < lookup.size and name in mean_cov:
        lookup[idx] = mean_cov[name]
mean_img = nib.Nifti1Image(lookup[dat], atl.affine)
drv_img = nib.Nifti1Image(np.isin(dat, [lab_index[p] for p in DRIVERS]).astype(np.uint8), atl.affine)
display = plotting.plot_stat_map(mean_img, bg_img=TEMPLATE, cut_coords=(-6, 50, -10), display_mode="ortho",
                                 cmap="viridis", vmin=0, vmax=1, colorbar=True, threshold=0.001,
                                 title="Mean coverage across 90 subjects; red outline = six driver parcels")
display.add_contours(drv_img, levels=[0.5], colors="red", linewidths=1.5)
display.savefig(OUT + "/fig5_mean_coverage_map_six_parcels.png", dpi=150)
display.close()

# ---------- 6: heatmap, parcels x subjects (62 DMN/FPN parcels) ----------
roi = sorted(csv.DictReader(open(ROOT + "/roi_definition/rois_DMN_FPN.tsv"), delimiter="\t"), key=lambda r: int(r["matrix_position"]))
dmn = [r["parcel_name"] for r in roi if r["network"] == "Default"]
fpn = [r["parcel_name"] for r in roi if r["network"] == "FrontoParietal"]
parcels = dmn + fpn
order = sorted(range(len(subs_all)), key=lambda i: (GROUPS.index(grp[subs_all[i]]), subs_all[i]))
subs_sorted = [subs_all[i] for i in order]
M = np.array([[cov[s][p] for s in subs_sorted] for p in parcels])
cmap = ListedColormap(["#d73027", "#fee08b", "#66bd63"])
norm = BoundaryNorm([0, 0.20, 0.35, 1.0001], cmap.N)
fig, ax = plt.subplots(figsize=(14, 9), dpi=150)
im = ax.imshow(M, aspect="auto", cmap=cmap, norm=norm, interpolation="nearest")
ax.set_yticks(range(len(parcels))); ax.set_yticklabels(parcels, fontsize=6)
for x in [i for i in range(1, len(subs_sorted)) if grp[subs_sorted[i]] != grp[subs_sorted[i - 1]]]:
    ax.axvline(x - 0.5, color="black", lw=1)
ax.axhline(len(dmn) - 0.5, color="black", lw=1.2)
ax.set_xticks([]); ax.set_xlabel("Subjects, grouped MC | EB | LB (sorted by ID within group)")
ax.set_title("Coverage per DMN (top 39) and FPN (bottom 23) parcel × subject; colour boundaries at 0.20 and 0.35", fontsize=10)
cb = fig.colorbar(im, ax=ax, ticks=[0.10, 0.275, 0.675], fraction=0.02, pad=0.01)
cb.ax.set_yticklabels(["< 0.20", "0.20–0.35", "≥ 0.35"])
fig.tight_layout(); fig.savefig(OUT + "/fig6_coverage_heatmap_62parcels_x_subjects.png"); plt.close(fig)

# ---------- 7: exclusions by threshold and group (rule A on the 62 parcels) ----------
thr = np.round(np.arange(0.10, 0.3501, 0.01), 2)
tot = {g: sum(1 for s in subs_all if grp[s] == g) for g in GROUPS}
counts = {g: [] for g in GROUPS}
for t in thr:
    ex = {g: 0 for g in GROUPS}
    for s in subs_all:
        if any(cov[s][p] < t for p in parcels):
            ex[grp[s]] += 1
    for g in GROUPS:
        counts[g].append(ex[g])
with open(OUT + "/exclusions_by_threshold_group.tsv", "w", newline="") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["threshold", "MC", "EB", "LB", "total"])
    for i, t in enumerate(thr):
        w.writerow(["%.2f" % t, counts["MC"][i], counts["EB"][i], counts["LB"][i],
                    counts["MC"][i] + counts["EB"][i] + counts["LB"][i]])
fig, ax = plt.subplots(figsize=(8.5, 5.5), dpi=150)
for g in GROUPS:
    ax.plot(thr, counts[g], marker="o", ms=3, color=GCOL[g], label="%s (group n = %d)" % (g, tot[g]))
ax.plot(thr, [sum(counts[g][i] for g in GROUPS) for i in range(len(thr))], color="black", ls="--", lw=1.2, label="Total")
ymax = max(counts["MC"][-1] + counts["EB"][-1] + counts["LB"][-1], 40)
ax.set_ylim(0, ymax * 1.1)
ax.axvline(0.20, color="grey", ls=":", lw=1.2)
ax.axvline(0.35, color="grey", ls=":", lw=1.2)
ax.text(0.202, ymax * 1.02, "0.20 (chosen)", fontsize=8, color="dimgray")
ax.text(0.352, ymax * 1.02, "0.35 (XCP-D config)", fontsize=8, color="dimgray")
ax.set_xlabel("Minimum parcel coverage threshold (62 DMN/FPN parcels, rule A)")
ax.set_ylabel("Number of excluded participants")
ax.set_title("Exclusions by coverage threshold and group")
ax.legend(frameon=False, fontsize=9, loc="upper left")
ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout(); fig.savefig(OUT + "/fig7_exclusions_by_threshold_group.png"); plt.close(fig)
print("written to", OUT)
