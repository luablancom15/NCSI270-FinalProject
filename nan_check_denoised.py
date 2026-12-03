#!/usr/bin/env python3
"""Read-only NaN/Inf/constant-volume check of the XCP-D denoised BOLD (space MNI152NLin2009cAsym res-2).
Subjects: 8 at-risk (low anatomical coverage from the QC, or >50 % censoring or the highest censoring)
and 2 reference subjects. Both strategies (36P and aCompCor) of the 0.20 run are checked.
Writes only nan_check_denoised_bold.tsv in roi_definition/post_xcpd_qc/."""
import csv, os, sys
import numpy as np, nibabel as nib
ROOT = "/hickory/users/l/u/luabm/derivatives"
OUT = ROOT + "/roi_definition/post_xcpd_qc"
FM = ROOT + "/fmriprep_out"
RISK = {"3962": "low anat coverage (QC)", "3914": "low anat coverage (QC)", "3861": "low anat coverage (QC)",
        "3946": "low anat coverage (QC)", "3941": "censoring 53.8%", "3882": "censoring 53.1%",
        "3895": "censoring 24.8%", "3963": "censoring 21.3%"}
REF = {"2975": "reference (typical QC)", "3916": "reference (high anat coverage)"}
RUNS = ["xcpd_36P_mincov0p20", "xcpd_acompcor_mincov0p20"]
BOLDN = "space-MNI152NLin2009cAsym_res-2_desc-denoised_bold.nii.gz"
rows = []
for run in RUNS:
    for s, why in list(RISK.items()) + list(REF.items()):
        p = "%s/%s/xcp_d/sub-%s/func/sub-%s_task-rest_run-01_%s" % (ROOT, run, s, s, BOLDN)
        mp = "%s/sub-%s/func/sub-%s_task-rest_run-01_space-MNI152NLin2009cAsym_res-2_desc-brain_mask.nii.gz" % (FM, s, s)
        img = nib.load(p)
        data = np.asanyarray(img.dataobj, dtype=np.float32)
        mask = np.asanyarray(nib.load(mp).dataobj) > 0
        n_t = data.shape[-1]
        nan_all = int(np.isnan(data).sum())
        inf_all = int(np.isinf(data).sum())
        d_in = data[mask]                       # voxels x time, inside brain mask
        nan_in = int(np.isnan(d_in).sum())
        vols_allnan = int(sum(np.isnan(data[..., t]).all() for t in range(n_t)))
        with np.errstate(invalid="ignore"):
            sd = np.nanstd(d_in, axis=1)
        const_vox = int(np.sum((sd == 0) | np.isnan(sd)))
        mean_in = float(np.nanmean(d_in))
        nan_vox = int(np.isnan(d_in).any(axis=1).sum())
        rows.append([run, s, why, data.shape[:3], n_t, int(mask.sum()), nan_all, inf_all, nan_in, nan_vox,
                     vols_allnan, const_vox, round(mean_in, 3)])
        print(rows[-1], flush=True)
        del data, d_in
with open(OUT + "/nan_check_denoised_bold.tsv", "w") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["run", "subject", "reason", "grid_shape", "n_volumes", "mask_voxels", "nan_total", "inf_total",
                "nan_inside_mask", "voxels_with_any_nan", "all_nan_volumes", "constant_or_nan_voxels_in_mask",
                "mean_inside_mask"])
    w.writerows(rows)
print("written", len(rows), "rows")
