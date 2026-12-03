#!/usr/bin/env python3
"""Brain map of the 62 DMN and FPN parcels coloured by network (cross-sections and surface view), and a table of
parcels by hemisphere and network. Read-only on the ROI definition; writes only inside roi_figures/."""
import csv, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
import nibabel as nib
from nilearn import plotting

ROOT = "/hickory/users/l/u/luabm/derivatives"
OUT = ROOT + "/roi_figures"
os.makedirs(OUT, exist_ok=True)
ATLAS = "/proj/grwulab/ACMLab_Skills/brain-mri-preprocess/assets/shared_atlases/atlas-Gordon333Ext/atlas-Gordon333Ext_space-MNI152NLin2009cAsym_res-01_dseg.nii.gz"
ATLAS_TSV = "/proj/grwulab/ACMLab_Skills/brain-mri-preprocess/assets/shared_atlases/atlas-Gordon333Ext/atlas-Gordon333Ext_dseg.tsv"
TEMPLATE = "/proj/grwulab/templateflow/tpl-MNI152NLin2009cAsym/tpl-MNI152NLin2009cAsym_res-01_T1w.nii.gz"
NETCOL = {"DMN": "#d62728", "FPN": "#1f77b4"}

roi = sorted(csv.DictReader(open(ROOT + "/roi_definition/rois_DMN_FPN.tsv"), delimiter="\t"), key=lambda r: int(r["matrix_position"]))
assert len(roi) == 62
lab_index = {r["label"]: int(r["index"]) for r in csv.DictReader(open(ATLAS_TSV), delimiter="\t")}

# ---------- table by hemisphere and network ----------
counts = {}
for r in roi:
    net = "DMN" if r["network"] == "Default" else "FPN"
    counts[(net, r["hemisphere"])] = counts.get((net, r["hemisphere"]), 0) + 1
assert counts[("DMN", "L")] == 18 and counts[("DMN", "R")] == 21 and counts[("FPN", "L")] == 8 and counts[("FPN", "R")] == 15
with open(OUT + "/parcels_by_network_and_hemisphere.tsv", "w", newline="") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["network", "left", "right", "total", "label_in_atlas"])
    w.writerow(["DMN (Default)", counts[("DMN", "L")], counts[("DMN", "R")], counts[("DMN", "L")] + counts[("DMN", "R")], "Default"])
    w.writerow(["FPN (FrontoParietal)", counts[("FPN", "L")], counts[("FPN", "R")], counts[("FPN", "L")] + counts[("FPN", "R")], "FrontoParietal"])
    w.writerow(["Total", counts[("DMN", "L")] + counts[("FPN", "L")], counts[("DMN", "R")] + counts[("FPN", "R")], 62, ""])
with open(OUT + "/parcel_list_by_network_and_hemisphere.tsv", "w", newline="") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["network", "hemisphere", "parcel_index", "parcel_name", "matrix_position"])
    for net_lab, net_key in [("DMN", "Default"), ("FPN", "FrontoParietal")]:
        for hemi in ["L", "R"]:
            for r in roi:
                if r["network"] == net_key and r["hemisphere"] == hemi:
                    w.writerow([net_lab, hemi, r["parcel_index"], r["parcel_name"], r["matrix_position"]])

# ---------- brain map ----------
atl = nib.load(ATLAS)
dat = np.asanyarray(atl.dataobj).astype(np.int32)
net_map = np.zeros(dat.shape, dtype=np.float32)
for r in roi:
    val = 1.0 if r["network"] == "Default" else 2.0
    net_map[dat == lab_index[r["parcel_name"]]] = val
net_img = nib.Nifti1Image(net_map, atl.affine)
cmap = ListedColormap([NETCOL["DMN"], NETCOL["FPN"]])

disp = plotting.plot_roi(net_img, bg_img=TEMPLATE, display_mode="ortho", cut_coords=(-6, 50, -10),
                         cmap=cmap, vmin=0.5, vmax=2.5, colorbar=False, alpha=0.85,
                         title="62 parcels by network: red = DMN (39), blue = FPN (23)")
disp.savefig(OUT + "/fig_roi_crosssections_by_network.png", dpi=150)
disp.close()

fig, _ = plotting.plot_img_on_surf(net_img, views=["lateral", "medial"], hemispheres=["left", "right"],
                                title="62 parcels by network (surface): red = DMN, blue = FPN",
                                colorbar=False, cmap=cmap, vmin=0.5, vmax=2.5, threshold=0.5,
                                bg_on_data=False, inflate=True)
fig.savefig(OUT + "/fig_roi_surface_by_network.png", dpi=150)
plt.close("all")

with open(OUT + "/README.txt", "w") as f:
    f.write("Colours: red = DMN (Default, 39 parcels: 18 L, 21 R); blue = FPN (FrontoParietal, 23 parcels: 8 L, 15 R).\n"
            "Surface view projects the volumetric parcels onto the cortical surface (nilearn plot_img_on_surf).\n")
print("written to", OUT)
