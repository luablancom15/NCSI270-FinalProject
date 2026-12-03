#!/usr/bin/env python3
"""QC of the XCP-D denoised BOLD, voxel level, read-only. One file per task (SLURM array).
Input: manifest.tsv (strategy, subject) of the primary sample; index = SLURM_ARRAY_TASK_ID.
Pre-specified criteria (fixed before running):
  HARD FAIL: any NaN or Inf in the denoised BOLD; any all-NaN volume; number of volumes != rows of outliers.tsv.
  FLAG (reported, not excluded): Spearman(DVARS, FD) > 0.30 after denoising; > 1 % of mask voxels with zero temporal variance.
DVARS_t = sqrt(mean over mask voxels of (I_t - I_{t-1})^2), t = 2..T. FD from motion.tsv.
Writes one row per file to denoised_qc_parts/<strategy>_<subject>.tsv."""
import csv, os, sys
import numpy as np, nibabel as nib
from scipy import ndimage, stats
ROOT = "/hickory/users/l/u/luabm/derivatives"
QC = ROOT + "/roi_definition/post_xcpd_qc"
RUN = {"36P": "xcpd_36P_mincov0p20", "aCompCor": "xcpd_acompcor_mincov0p20"}
BOLDN = "space-MNI152NLin2009cAsym_res-2_desc-denoised_bold.nii.gz"
man = [l.rstrip("\n").split("\t") for l in open(QC + "/denoised_qc_manifest.tsv")][1:]
i = int(sys.argv[1]) if len(sys.argv) > 1 else int(os.environ.get("SLURM_ARRAY_TASK_ID", "0"))  # index passed explicitly: --cleanenv drops SLURM variables
strat, s = man[i]
run = RUN[strat]
os.makedirs(QC + "/denoised_qc_parts", exist_ok=True)
prefix = "sub-%s_task-rest_run-01_" % s
base = "%s/%s/xcp_d/sub-%s/func/%s" % (ROOT, run, s, prefix)
data_img = nib.load(base + BOLDN)
data = np.asanyarray(data_img.dataobj, dtype=np.float32)
mask = np.asanyarray(nib.load("%s/fmriprep_out/sub-%s/func/%sspace-MNI152NLin2009cAsym_res-2_desc-brain_mask.nii.gz" % (ROOT, s, prefix)).dataobj) > 0
T = data.shape[-1]
outl = [r[0].strip() for r in csv.reader(open(base + "outliers.tsv"), delimiter="\t")][1:]
mot = list(csv.DictReader(open(base + "motion.tsv"), delimiter="\t"))
fd = np.array([float(r["framewise_displacement"]) if r["framewise_displacement"] not in ("", "n/a") else np.nan for r in mot])
n_nan = int(np.isnan(data).sum()); n_inf = int(np.isinf(data).sum())
vol_allnan = int(sum(np.isnan(data[..., t]).all() for t in range(T)))
X = data[mask]                                      # voxels x time
sd = np.nanstd(X, axis=1)
zero_var = (sd == 0) | np.isnan(sd)
interior = ndimage.binary_erosion(mask, iterations=1)
zv_full = np.zeros(mask.shape, bool); zv_full[mask] = zero_var
zv_edge = int((zv_full & ~interior).sum())
zv_int = int((zv_full & interior).sum())
dX = np.diff(X, axis=1)
dvars = np.sqrt(np.nanmean(dX.astype(np.float64) ** 2, axis=0))   # length T-1
fd_t = fd[1:]
ok = np.isfinite(dvars) & np.isfinite(fd_t)
rho = stats.spearmanr(dvars[ok], fd_t[ok]).correlation if ok.sum() > 5 else np.nan
vox_mean = np.nanmean(X, axis=1)
vox_sd_time = np.nanmean(sd)
n_out = len(outl)
len_match = (T == n_out)
hard = (n_nan > 0) or (n_inf > 0) or (vol_allnan > 0) or (not len_match)
flag_rho = bool(np.isfinite(rho) and rho > 0.30)
flag_zv = (zv_full.sum() / mask.sum()) > 0.01
row = [strat, s, T, n_out, int(len_match), mask.sum(), n_nan, n_inf, vol_allnan,
       int(zv_full.sum()), zv_edge, zv_int, "%.3f" % (zv_full.sum() / mask.sum() * 100),
       "%.4f" % np.nanmean(vox_mean), "%.4f" % vox_sd_time,
       "%.4f" % np.nanmedian(dvars), "%.4f" % np.nanpercentile(dvars, 95), "%.3f" % rho,
       "HARD_FAIL" if hard else "pass", "yes" if flag_rho else "no", "yes" if flag_zv else "no"]
hdr = ["strategy", "subject", "n_volumes", "n_outlier_rows", "length_matches", "mask_voxels", "nan_total", "inf_total",
       "all_nan_volumes", "zero_var_voxels", "zero_var_edge", "zero_var_interior", "zero_var_pct_mask",
       "mean_in_mask", "mean_temporal_sd_in_mask", "DVARS_median", "DVARS_p95", "spearman_DVARS_FD",
       "hard_status", "flag_DVARS_FD_gt_0.30", "flag_zero_var_gt_1pct"]
with open(QC + "/denoised_qc_parts/%s_%s.tsv" % (strat, s), "w", newline="") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(hdr); w.writerow(row)
print(row, flush=True)
