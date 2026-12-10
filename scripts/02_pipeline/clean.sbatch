#!/bin/bash
# Stage 3 of 3: check a profiled batch and, only if the check passes, free its storage.
# Submitted by scripts/batch.sh.
#
#   1. scripts/02_pipeline/check_batch.sh <batch>  (every sample profiled; see that script)
#      fails -> nothing is removed, the job exits 1
#   2. removes results/cmd_download/<batch>/fastq/  (~1 TB; can be downloaded again
#      from the manifest) and the batch's nextflow work dir on scratch (~1-1.5 TB;
#      -resume is no longer possible afterwards)
#
# Kept: manifest, samplesheets, results/cmd_results/<batch>/{out,state,check_report.txt}.
#SBATCH -p staging
#SBATCH -c 1
#SBATCH --mem 2G
#SBATCH -t 04:00:00
set -uo pipefail
source "${PROJECT_DIR:-/gpfs/work4/0/prjs1784/publicdata_osmoadaptation}/scripts/config.sh"

BATCH=$(batch_name "${1:?usage: clean.sbatch batch_NN}") || exit 2
B=$DL_ROOT/$BATCH
D=$RES_ROOT/$BATCH
fail_marker "$BATCH" clean
echo "clean $BATCH  job ${SLURM_JOB_ID:--}  $(date '+%F %T')"

# 1. check
if ! bash "$PIPE/check_batch.sh" "$BATCH"; then
  echo "check failed: nothing removed (see $D/check_report.txt)" >&2
  exit 1
fi
mark "$BATCH" checked "$(tail -n 1 "$D/check_report.txt")"

# 2. remove. The work dir is the one the last nextflow run used, and must be a
# $WORK_ROOT/osmoflow_<batch>_work dir; the FASTQ dir must be the batch's own.
work=$(tail -n 1 "$D/.nextflow/history" | grep -o -- '-work-dir [^ ]*' | cut -d' ' -f2)
[ -n "$work" ] || work=$(work_dir_of "$BATCH")
case "$work" in
  "$WORK_ROOT"/osmoflow_*_work) ;;
  *) echo "refusing to remove work dir outside $WORK_ROOT/osmoflow_*_work: $work" >&2; exit 1 ;;
esac
fq=$B/fastq

gb=0
if [ -d "$fq" ]; then
  gb=$(du -sb "$fq" | awk '{printf "%.0f", $1/1e9}')
  echo "removing $fq ($gb GB)"
  rm -rf --one-file-system -- "$fq" || { echo "could not remove all of $fq" >&2; exit 1; }
fi
if [ -d "$work" ]; then
  echo "removing $work  $(date '+%T')"
  rm -rf --one-file-system -- "$work" || { echo "could not remove all of $work" >&2; exit 1; }
fi
mark "$BATCH" cleaned "removed fastq ($gb GB) and $(basename "$work")"
echo "done  $(date '+%F %T')"
