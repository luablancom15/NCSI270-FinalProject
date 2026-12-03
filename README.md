# Project code: DMN–FPN coupling (ds001747, Gordon333Ext)

Paths are absolute on Longleaf (`/hickory/users/l/u/luabm/...`). Outputs are written to `derivatives/`.

## Folders and order of use

| Folder | Step | Files |
|---|---|---|
| `01_xcpd_runners/` | XCP-D runs (0.35 and 0.20 min-coverage), one SBATCH job per subject and strategy | `run_xcpd_subject.sh`, `run_xcpd_subject_mincov.sh` |
| `02_roi_and_coverage/` | ROI definition, parcel coverage, coverage rules, Harvard-Oxford check of parcel locations | `build_roi_definition.py`, `coverage_per_parcel.py`, `read_only_checks.py`, `analysis_sets_and_locations.py`, `check_ho_mapping.py`, `verify_mincov020.py`, `tolerance_check.py` |
| `03_post_xcpd_qc/` | Post-XCP-D QC: motion/censoring, matrix checks, final analysis sets, NaN and zero-variance voxels, denoised-BOLD QC (DVARS vs FD), QC-FC, group checks on motion and coverage | `post_xcpd_qc.py`, `final_sets.py`, `nan_check_denoised.py`, `run_nan_check.sbatch`, `zero_variance_voxels.py`, `run_zero_variance.sbatch`, `motion_by_group.py`, `coverage_by_group.py`, `order_check_mincov020.py`, `denoised_bold_qc.py`, `run_denoised_qc.sbatch`, `qcfc_and_dvars_summary.py` |
| `04_coupling_and_inference/` | Subject-level Pearson/Fisher z and DMN–FPN block, group descriptives, inferential models (ANOVA, ANCOVA, edge-wise FDR), sensitivity models | `subject_coupling.py`, `group_figures.py`, `inferential_coupling.py`, `run_coupling_analysis.sh`, `diagnose_relmat.py`, `sensitivity_group_models.py` |
| `05_demographics/` | Demographics, sex and age figures, Table 1 (90 subjects and primary 79) | `make_demographics.py`, `sex_overall.py`, `sex_by_group_donuts.py`, `table1_90.py`, `make_table1_primary79.py` |
| `06_figures/` | QC figures, mean-coverage map, ROI maps, coupling histogram and heatmaps, assumption and model figures | `make_qc_figures.py`, `make_mean_coverage_map_v2.py`, `make_roi_maps.py`, `make_coupling_extra.py`, `make_group_and_assumption_figures.py`, `make_model_figures.py` |
| `07_flowcharts/` | Graphviz sources of the flowcharts (render with `dot -Tpng file.dot -o file.png`) | `*.dot` |

Suggested run order: 01 → 02 → 03 (after the SLURM array jobs finish) → 04 → 05 → 06 → 07.

## Environment
- Most Python scripts run inside the lab container `/proj/grwulab/containers/fmriprep-24.1.1.sif`, which provides nibabel, nilearn, scipy and matplotlib:
  `apptainer exec --cleanenv -B /proj,/hickory /proj/grwulab/containers/fmriprep-24.1.1.sif python3 <script.py>`
- Scripts that use only the standard library (`build_roi_definition.py`, `read_only_checks.py`, `analysis_sets_and_locations.py`'s non-image parts, `subject_coupling.py` needs numpy) can also run with the module Python, but the container is the reference environment.
- Two lab-internal scripts were used for QC but are not included here: the spatial coverage check `fmri_space_qc.py` (run through the lab's skill runner) and the preprocessing runners. They must be cited from the lab skill documentation, not copied.
- The clean environment for the coverage QC was `~/qc_clean_env` (Python venv with `numpy<2`, nibabel 5.4.2, scipy 1.17.1), created with `python3 -m venv` and `pip install "numpy<2" nibabel scipy`.

## Known issues fixed during the project (see the decision log)
- `denoised_bold_qc.py` originally read the SLURM array index from the environment; under `apptainer --cleanenv` that variable is dropped, so all tasks processed subject 0. The index is now passed as an argument (`run_denoised_qc.sbatch` passes `$SLURM_ARRAY_TASK_ID`).
- Harvard-Oxford label indices are off by one relative to the XML index (image value = XML index + 1); fixed in `analysis_sets_and_locations.py`.
- Pearson correlations must use non-censored volumes to reproduce XCP-D matrices; fixed in `subject_coupling.py`.

## Not included as files (run inline during the project)
A few one-off commands were run directly in the shell and are not saved as files: the coverage scatter of the 90 subjects (`coverage_scatter.png`, first version), the first list of excluded subjects by group, and the directory/file moves that reconciled XCP-D output folders. Their results are in the corresponding TSV and PNG outputs.
