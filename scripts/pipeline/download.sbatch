#!/bin/bash
# Stage 1 of 3: download one batch's FASTQ files from ENA (resumable, md5-checked)
# into results/cmd_download/<batch>/fastq/. Submitted by scripts/batch.sh.
#
# Time limit: up to 24 h, but Slurm may start it with as little as 2 h (--time-min),
# e.g. before a maintenance window. 15 min before the limit the job requeues itself
# (same job id, so the jobs waiting on it stay valid) and resumes where it stopped,
# up to MAX_RESTARTS times.
#
# Retries the whole batch up to 3 times per run (download_batch.sh skips finished
# files), then fails, so the osmoflow job waiting on it is cancelled. Files ENA no
# longer serves: see results/cmd_download/<batch>/fastq/failed_<batch>.txt, then either
# resubmit, or submit with ALLOW_INCOMPLETE=1 to run without them.
#SBATCH -p staging
#SBATCH -c 4
#SBATCH --mem 4G
#SBATCH -t 1-00:00:00
#SBATCH --time-min 02:00:00
#SBATCH --signal=B:USR1@900
#SBATCH --requeue
#SBATCH --open-mode=append
set -uo pipefail
source "${PROJECT_DIR:-/gpfs/work4/0/prjs1784/publicdata_osmoadaptation}/scripts/config.sh"
MAX_RESTARTS=10

BATCH=$(batch_name "${1:?usage: download.sbatch batch_NN}") || exit 2
B=$DL_ROOT/$BATCH
fail_marker "$BATCH" download
[ -f "$B/manifest.tsv" ] || { echo "no manifest at $B" >&2; exit 2; }
echo "download $BATCH  job ${SLURM_JOB_ID:--}  restart ${SLURM_RESTART_COUNT:-0}  $(date '+%F %T')"

download_all() {
  for attempt in 1 2 3; do
    BATCH_DIR=$B bash "$PIPE/download_batch.sh" "$B/fastq" "$DL_JOBS" && return 0
    [ "$attempt" -lt 3 ] && { echo "attempt $attempt incomplete; retrying in 10 min" >&2; sleep 600; }
  done
  return 1
}

# near the time limit: requeue this job (it resumes the partial files) instead of failing
on_time_limit() {
  if [ "${SLURM_RESTART_COUNT:-0}" -lt "$MAX_RESTARTS" ]; then
    echo "time limit near ($(date '+%F %T')): requeueing" >&2
    trap - EXIT                        # not a failure: no download.failed marker
    scontrol requeue "$SLURM_JOB_ID"   # ends this run; the job keeps its id
    exit 0
  fi
  echo "time limit near and $MAX_RESTARTS restarts used: giving up" >&2
  exit 1
}
trap on_time_limit USR1

# in the background, so the USR1 trap fires right away instead of after the download
download_all &
wait $!
rc=$?
if [ "$rc" -eq 0 ]; then
  rm -f "$B/fastq/failed_$BATCH.txt"
  mark "$BATCH" downloaded "$(($(wc -l < "$B/manifest.tsv") - 1)) files, $(du -sb "$B/fastq" | awk '{printf "%.0f", $1/1e9}') GB"
  exit 0
fi
echo "download incomplete after 3 attempts" >&2
exit 1
