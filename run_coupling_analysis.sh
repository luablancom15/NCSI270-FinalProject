#!/bin/bash
# Bundle: DMN–FPN coupling analysis, descriptive step (part 1) and inferential step (part 2).
# Inputs are the XCP-D outputs at min-coverage 0.20 (xcpd_36P_mincov0p20, xcpd_acompcor_mincov0p20)
# and the decision files in roi_definition/post_xcpd_qc/. Runs inside the lab container for its Python packages.
# Usage: bash run_coupling_analysis.sh
set -euo pipefail
DIR=/hickory/users/l/u/luabm/derivatives/roi_definition/coupling
IMG=/proj/grwulab/containers/fmriprep-24.1.1.sif
module load apptainer/1.5.0
cd "$DIR"
# Part 1: subject-level coupling (Pearson on non-censored volumes, check vs XCP-D, Fisher z, block and reference means)
apptainer exec --cleanenv -B /proj,/hickory "$IMG" python3 subject_coupling.py
# Part 1: descriptive group summaries and figures
apptainer exec --cleanenv -B /proj,/hickory "$IMG" python3 group_figures.py
# Part 2: inferential analysis (ANOVA, ANCOVA, sensitivity, edge-wise FDR)
if [ -f inferential_coupling.py ]; then
  apptainer exec --cleanenv -B /proj,/hickory "$IMG" python3 inferential_coupling.py
fi
echo "coupling analysis finished"
