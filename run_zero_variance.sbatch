#!/bin/bash
#SBATCH -J zero_var_post
#SBATCH -c 8
#SBATCH --mem=48g
#SBATCH -t 03:00:00
#SBATCH -o /hickory/users/l/u/luabm/derivatives/roi_definition/post_xcpd_qc/zero_variance.out
#SBATCH -e /hickory/users/l/u/luabm/derivatives/roi_definition/post_xcpd_qc/zero_variance.err
module load apptainer/1.5.0
apptainer exec --cleanenv -B /proj,/hickory /proj/grwulab/containers/fmriprep-24.1.1.sif python3 /hickory/users/l/u/luabm/derivatives/roi_definition/post_xcpd_qc/zero_variance_voxels.py
