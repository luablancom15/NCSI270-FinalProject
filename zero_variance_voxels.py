#!/usr/bin/env python3
"""Read-only: where are the voxels with zero temporal variance inside the brain mask of the XCP-D denoised BOLD?
For the 10 subjects of the NaN check, both strategies of the 0.20 run. Reports whether they are at the mask edge,
whether their values are zero, and whether they fall inside any Gordon333Ext parcel or inside the 62 DMN/FPN parcels.
Writes only zero_variance_voxels.tsv in roi_definition/post_xcpd_qc/."""
import csv
import numpy as np, nibabel as nib
from scipy import ndimage
from nilearn.image import resample_to_img
ROOT = "/hickory/users/l/u/luabm/derivatives"
OUT = ROOT + "/roi_definition/post_xcpd_qc"
FM = ROOT + "/fmriprep_out"
ATLAS = "/proj/grwulab/ACMLab_Skills/brain-mri-preprocess/assets/shared_atlases/atlas-Gordon333Ext/atlas-Gordon333Ext_space-MNI152NLin2009cAsym_res-01_dseg.nii.gz"
ROIS = set(int(r["parcel_index"]) for r in csv.DictReader(open(ROOT + "/roi_definition/rois_DMN_FPN.tsv"), delimiter="\t"))
SUBS = ["3962", "3914", "3861", "3946", "3941", "3882", "3895", "3963", "2975", "3916"]
RUNS = ["xcpd_36P_mincov0p20", "xcpd_acompcor_mincov0p20"]
BOLDN = "space-MNI152NLin2009cAsym_res-2_desc-denoised_bold.nii.gz"
atl_img = nib.load(ATLAS)
rows = []
for run in RUNS:
    for s in SUBS:
        bold = nib.load("%s/%s/xcp_d/sub-%s/func/sub-%s_task-rest_run-01_%s" % (ROOT, run, s, s, BOLDN))
        mask_img = nib.load("%s/sub-%s/func/sub-%s_task-rest_run-01_space-MNI152NLin2009cAsym_res-2_desc-brain_mask.nii.gz" % (FM, s, s))
        data = np.asanyarray(bold.dataobj, dtype=np.float32)
        mask = np.asanyarray(mask_img.dataobj) > 0
        sd = np.std(data[mask], axis=1)
        zero_var = np.zeros(mask.shape, dtype=bool)
        zero_var[mask] = (sd == 0)
        vals = data[zero_var]                      # voxels x time
        all_zero = int(np.sum(np.all(vals == 0, axis=1))) if vals.size else 0
        const_nonzero = int(zero_var.sum()) - all_zero
        interior = ndimage.binary_erosion(mask, iterations=1)
        at_edge = int(np.sum(zero_var & ~interior))
        # atlas on the BOLD grid
        atl = resample_to_img(atl_img, bold, interpolation="nearest")
        a = np.asanyarray(atl.dataobj).astype(int)
        in_any = int(np.sum(zero_var & (a > 0)))
        in_roi = int(np.sum(zero_var & np.isin(a, list(ROIS))))
        rows.append([run, s, int(mask.sum()), int(zero_var.sum()), all_zero, const_nonzero, at_edge, in_any, in_roi])
        print(rows[-1], flush=True)
        del data
with open(OUT + "/zero_variance_voxels.tsv", "w", newline="") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["run", "subject", "mask_voxels", "zero_variance_voxels", "all_zero_values", "constant_nonzero_values",
                "at_mask_edge_1vox", "inside_any_gordon_parcel", "inside_dmn_fpn_parcels"])
    w.writerows(rows)
print("written", len(rows))
