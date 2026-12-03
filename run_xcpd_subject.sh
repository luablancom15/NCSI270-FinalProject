#!/bin/bash
# Run XCP-D 0.10.1 on one subject with explicit settings, in an isolated output folder.
# Usage: run_xcpd_subject.sh <subject_id_without_sub-> <36P|acompcor>
set -euo pipefail

SUB="${1:?subject id}"
STRAT="${2:?strategy: 36P or acompcor}"

ROOT=/hickory/users/l/u/luabm/derivatives
FMRIPREP_DIR=$ROOT/fmriprep_out
ATLAS_DIR=/proj/grwulab/ACMLab_Skills/brain-mri-preprocess/assets/shared_atlases
IMG=/proj/grwulab/containers/xcp_d-0.10.1.sif
TEMPLATEFLOW=/proj/grwulab/templateflow

case "$STRAT" in
  36P)      LABEL="xcpd_36P" ;;
  acompcor) LABEL="xcpd_acompcor" ;;
  *) echo "unknown strategy $STRAT"; exit 1 ;;
esac

FINAL=$ROOT/$LABEL
STAGE=$ROOT/work/xcpd_staging/$LABEL/sub-$SUB
WORK=$ROOT/work/xcpd_work/$LABEL/sub-$SUB
mkdir -p "$FINAL/xcp_d" "$STAGE" "$WORK"

module load apptainer/1.5.0
export APPTAINERENV_TEMPLATEFLOW_HOME=$TEMPLATEFLOW

apptainer run --cleanenv -B /proj,/hickory,/work "$IMG" \
  "$FMRIPREP_DIR" "$STAGE" participant \
  --participant-label "$SUB" \
  --mode none \
  --input-type fmriprep \
  --file-format nifti \
  --nuisance-regressors "$STRAT" \
  --despike n \
  --combine-runs n \
  --abcc-qc n \
  --linc-qc n \
  --warp-surfaces-native2std n \
  --fd-thresh 0.3 \
  --output-type interpolated \
  --motion-filter-type none \
  --smoothing 0 \
  --lower-bpf 0.01 \
  --upper-bpf 0.08 \
  --min-coverage 0.35 \
  --atlases Gordon333Ext \
  --create-matrices all \
  -d custom_atlases="$ATLAS_DIR" \
  --nprocs 4 \
  --omp-nthreads 4 \
  --mem-gb 28 \
  -w "$WORK" \
  --clean-workdir

# Move this subject's results into the final folder, only if XCP-D wrote them.
src="$STAGE/sub-$SUB"
if [[ -n "$src" && -d "$src" ]]; then
  rm -rf "$FINAL/xcp_d/sub-$SUB"
  mv "$src" "$FINAL/xcp_d/"
  echo "DONE sub-$SUB $LABEL -> $FINAL/xcp_d/sub-$SUB"
else
  echo "NO OUTPUT sub-$SUB $LABEL"
  exit 2
fi
