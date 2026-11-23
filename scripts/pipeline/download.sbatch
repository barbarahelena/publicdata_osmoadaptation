#!/bin/bash
# Stage 1 of 3: download one batch's FASTQ files from ENA (resumable, md5-checked)
# into results/cmd_download/<batch>/fastq/. Submitted by scripts/batch.sh.
#
# Retries the whole batch up to 3 times (download_batch.sh skips finished files),
# then fails, so the osmoflow job waiting on it is cancelled. Files ENA no longer
# serves: see results/cmd_download/<batch>/fastq/failed_<batch>.txt, then either
# resubmit, or submit with ALLOW_INCOMPLETE=1 to run without them.
#SBATCH -p staging
#SBATCH -c 4
#SBATCH --mem 4G
#SBATCH -t 4-00:00:00
set -uo pipefail
source "${PROJECT_DIR:-/gpfs/work4/0/prjs1784/publicdata_osmoadaptation}/scripts/config.sh"

BATCH=$(batch_name "${1:?usage: download.sbatch batch_NN}") || exit 2
B=$DL_ROOT/$BATCH
fail_marker "$BATCH" download
[ -f "$B/manifest.tsv" ] || { echo "no manifest at $B" >&2; exit 2; }
echo "download $BATCH  job ${SLURM_JOB_ID:--}  $(date '+%F %T')"

for attempt in 1 2 3; do
  if BATCH_DIR=$B bash "$PIPE/download_batch.sh" "$B/fastq" "$DL_JOBS"; then
    rm -f "$B/fastq/failed_$BATCH.txt"
    mark "$BATCH" downloaded "$(($(wc -l < "$B/manifest.tsv") - 1)) files, $(du -sb "$B/fastq" | awk '{printf "%.0f", $1/1e9}') GB"
    exit 0
  fi
  [ "$attempt" -lt 3 ] && { echo "attempt $attempt incomplete; retrying in 10 min" >&2; sleep 600; }
done
echo "download incomplete after 3 attempts" >&2
exit 1
