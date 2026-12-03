#!/usr/bin/env python3
"""Revised figure: mean parcel coverage across the 90 subjects, shown only for the 62 DMN/FPN parcels.
Red outline = the six parcels that drive coverage exclusions, labelled A–F. Slices at MNI x = -6, y = +50, z = -10.
Caption (title moved to the footer) includes orientation, parcel names, and threshold counts.
Coverage values: XCP-D 36P run at min-coverage 0.20 (coverage values are identical in the 0.35 run).
Read-only on pipeline outputs; writes fig5_mean_coverage_map_six_parcels_v2.png and its caption to qc_figures/."""
import csv, os, textwrap
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.cm import ScalarMappable
import nibabel as nib
from nilearn.image import resample_to_img

ROOT = "/hickory/users/l/u/luabm/derivatives"
OUT = ROOT + "/qc_figures"
BASE = "sub-%s_task-rest_run-01_space-MNI152NLin2009cAsym_seg-Gordon333Ext"
ATLAS = "/proj/grwulab/ACMLab_Skills/brain-mri-preprocess/assets/shared_atlases/atlas-Gordon333Ext/atlas-Gordon333Ext_space-MNI152NLin2009cAsym_res-01_dseg.nii.gz"
ATLAS_TSV = "/proj/grwulab/ACMLab_Skills/brain-mri-preprocess/assets/shared_atlases/atlas-Gordon333Ext/atlas-Gordon333Ext_dseg.tsv"
TEMPLATE = "/proj/grwulab/templateflow/tpl-MNI152NLin2009cAsym/tpl-MNI152NLin2009cAsym_res-01_T1w.nii.gz"
CUT = (-6.0, 50.0, -10.0)
DRIVERS = [("A", "L_Default_116", "DMN"), ("B", "L_Default_117", "DMN"), ("C", "L_Default_151", "DMN"),
           ("D", "R_Default_278", "DMN"), ("E", "R_Default_279", "DMN"), ("F", "R_FrontoParietal_170", "FPN")]
assert sum(1 for d in DRIVERS if d[2] == "DMN") == 5 and sum(1 for d in DRIVERS if d[2] == "FPN") == 1

# ---------- coverage per parcel across subjects ----------
subs = [r["subject"][4:] for r in csv.DictReader(open(ROOT + "/fmriprep_space_qc.tsv"), delimiter="\t")]
assert len(subs) == 90
roi = sorted(csv.DictReader(open(ROOT + "/roi_definition/rois_DMN_FPN.tsv"), delimiter="\t"), key=lambda r: int(r["matrix_position"]))
roi_names = [r["parcel_name"] for r in roi]
assert len(roi_names) == 62
cov = {}
for s in subs:
    rows = list(csv.reader(open("%s/xcpd_36P_mincov0p20/xcp_d/sub-%s/func/%s_stat-coverage_bold.tsv" % (ROOT, s, BASE % s)), delimiter="\t"))[1:]
    cov[s] = {r[0]: float(r[1]) for r in rows}
mean_cov = {p: float(np.mean([cov[s][p] for s in subs])) for p in roi_names}
n_lt035 = {p: sum(cov[s][p] < 0.35 for s in subs) for p in roi_names}
n_lt020 = {p: sum(cov[s][p] < 0.20 for s in subs) for p in roi_names}

# ---------- images, in canonical RAS orientation ----------
tmpl = nib.as_closest_canonical(nib.load(TEMPLATE))
T = np.asanyarray(tmpl.dataobj).astype(float)
aff = tmpl.affine
assert np.allclose(aff[:3, :3], np.diag(np.diag(aff[:3, :3])))
atl = nib.as_closest_canonical(resample_to_img(nib.load(ATLAS), tmpl, interpolation="nearest"))
A = np.asanyarray(atl.dataobj).round().astype(int)
assert A.shape == T.shape
lab_index = {r["label"]: int(r["index"]) for r in csv.DictReader(open(ATLAS_TSV), delimiter="\t")}

V = np.full(T.shape, np.nan)
for p in roi_names:
    m = A == lab_index[p]
    assert m.any(), p
    V[m] = mean_cov[p]
D = np.zeros(T.shape, dtype=int)            # 0 = none, 1..6 = driver letters A–F
for k, (L, p, net) in enumerate(DRIVERS, start=1):
    D[A == lab_index[p]] = k
drv_outline = (D > 0).astype(float)

nx, ny, nz = T.shape
xs = aff[0, 0] * np.arange(nx) + aff[0, 3]
ys = aff[1, 1] * np.arange(ny) + aff[1, 3]
zs = aff[2, 2] * np.arange(nz) + aff[2, 3]
ix = int(np.argmin(np.abs(xs - CUT[0])))
iy = int(np.argmin(np.abs(ys - CUT[1])))
iz = int(np.argmin(np.abs(zs - CUT[2])))
assert abs(xs[ix] - CUT[0]) <= 1 and abs(ys[iy] - CUT[1]) <= 1 and abs(zs[iz] - CUT[2]) <= 1

def plane(arr, kind):
    if kind == "sag":      # horizontal: y (anterior on the left), vertical: z
        a = arr[ix, :, :].T[:, ::-1]
        ext = [ys[-1], ys[0], zs[0], zs[-1]]
    elif kind == "cor":    # horizontal: x (left hemisphere on the left), vertical: z
        a = arr[:, iy, :].T
        ext = [xs[0], xs[-1], zs[0], zs[-1]]
    else:                  # axial: horizontal x (left on the left), vertical y (anterior on top)
        a = arr[:, :, iz].T
        ext = [xs[0], xs[-1], ys[0], ys[-1]]
    return a, ext

titles = {"sag": "Sagittal, x = %g mm" % CUT[0], "cor": "Coronal, y = %+g mm" % CUT[1], "axe": "Axial, z = %g mm" % CUT[2]}
orient = {"sag": ("A", "P"), "cor": ("L", "R"), "axe": ("L", "R")}
vert = {"sag": None, "cor": None, "axe": ("A", "P")}

fig = plt.figure(figsize=(16, 6.2), dpi=150)
axes = [fig.add_axes([0.01 + i * 0.315, 0.03, 0.285, 0.9]) for i in range(3)]
placed = {}
for ax, kind in zip(axes, ["sag", "cor", "axe"]):
    bg, ext = plane(T, kind)
    ov, _ = plane(V, kind)
    dd, _ = plane(D, kind)
    dout, _ = plane(drv_outline, kind)
    ax.imshow(bg, cmap="gray", origin="lower", extent=ext, aspect="equal")
    ax.imshow(np.ma.masked_invalid(ov), cmap="viridis", vmin=0, vmax=1, origin="lower", extent=ext,
              aspect="equal", interpolation="nearest", alpha=0.95)
    if dout.any():
        ax.contour(dout, levels=[0.5], colors="red", linewidths=1.3, origin="lower", extent=ext)
    h = np.linspace(ext[0], ext[1], dd.shape[1])
    v = np.linspace(ext[2], ext[3], dd.shape[0])
    for k, (L, p, net) in enumerate(DRIVERS, start=1):
        rr, cc = np.nonzero(dd == k)
        if rr.size:
            ax.text(h[cc].mean(), v[rr].mean(), L, color="white", fontsize=11, fontweight="bold", ha="center", va="center",
                    bbox=dict(boxstyle="round,pad=0.15", fc="black", ec="red", alpha=0.85))
            placed.setdefault(kind, []).append(L)
    left, right = orient[kind]
    ax.text(0.02, 0.5, left, transform=ax.transAxes, color="white", fontsize=11, fontweight="bold", va="center")
    ax.text(0.98, 0.5, right, transform=ax.transAxes, color="white", fontsize=11, fontweight="bold", va="center", ha="right")
    if vert[kind]:
        ax.text(0.5, 0.97, vert[kind][0], transform=ax.transAxes, color="white", fontsize=11, fontweight="bold", ha="center", va="top")
        ax.text(0.5, 0.03, vert[kind][1], transform=ax.transAxes, color="white", fontsize=11, fontweight="bold", ha="center", va="bottom")
    ax.set_title(titles[kind], fontsize=11)
    ax.set_xticks([]); ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)

cax = fig.add_axes([0.935, 0.2, 0.014, 0.6])
sm = ScalarMappable(norm=Normalize(0, 1), cmap="viridis")
sm.set_array([])
cb = fig.colorbar(sm, cax=cax, ticks=[0, 0.2, 0.35, 0.5, 0.75, 1.0])
cb.set_label("Mean parcel coverage\n(fraction of volume within BOLD mask)", fontsize=10)
cb.ax.tick_params(labelsize=9)
fig.savefig(OUT + "/fig5_mean_coverage_map_six_parcels_v3.png", bbox_inches="tight")
plt.close(fig)

print("letters placed per plane:", placed)
print("mean coverage:", {L: round(mean_cov[p], 3) for L, p, _ in DRIVERS})
print("subjects below 0.35:", {L: n_lt035[p] for L, p, _ in DRIVERS})
print("subjects below 0.20:", {L: n_lt020[p] for L, p, _ in DRIVERS})
print("written v3")
