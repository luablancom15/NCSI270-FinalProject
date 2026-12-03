#!/bin/bash
#SBATCH -J denoised_qc
#SBATCH -c 4
#SBATCH --mem=24g
#SBATCH -t 03:00:00
#SBATCH --array=0-157%16
#SBATCH -o /hickory/users/l/u/luabm/derivatives/roi_definition/post_xcpd_qc/denoised_qc_slurm/%A_%a.out
#SBATCH -e /hickory/users/l/u/luabm/derivatives/roi_definition/post_xcpd_qc/denoised_qc_slurm/%A_%a.err
module load apptainer/1.5.0
apptainer exec --cleanenv -B /proj,/hickory /proj/grwulab/containers/fmriprep-24.1.1.sif python3 /hickory/users/l/u/luabm/derivatives/roi_definition/post_xcpd_qc/denoised_bold_qc.py $SLURM_ARRAY_TASK_ID
