#!/bin/bash
# Stage 2 of 3: profile one downloaded batch with osmoflow. Submitted by scripts/batch.sh.
#
# Settings (as in the trials): fastp, read counts, all runs of a sample merged
# (--perform_runmerging), subsampled to 10M reads (pairs) per sample, no host removal.
# Reference database: osmo_refdb v11; OSMO_DB=/path/to/release scripts/batch.sh ... for another.
#
# Steps:
#   1. writes the samplesheet from the files actually downloaded (osmoflow_samplesheet.R:
#      results/cmd_download/<batch>/samplesheet_osmoflow.csv and samplesheet_excluded.tsv)
#   2. stops if any FASTQ file is missing or incomplete; ALLOW_INCOMPLETE=1 runs anyway,
#      leaving those runs (and samples without any complete run) out
#   3. runs osmoflow: output in results/cmd_results/<batch>/out, work dir
#      $WORK_ROOT/osmoflow_<batch>_work (~1-1.5 TB; removed by the clean stage)
#
# Always runs with -resume: resubmitting after a failure reuses the finished tasks.
# Expected per batch of ~280 samples: ~1-1.5 h, ~1,250 SBU (limit 12 h for the head job).
# Before a maintenance window, cap each task at 1 h so they can still start:
#   scripts/batch.sh submit ... -- -c /gpfs/work4/0/prjs1784/publicdata_osmoadaptation/scripts/02_pipeline/short_tasks.config
#SBATCH -p rome
#SBATCH -c 1
#SBATCH --mem 8G
#SBATCH -t 12:00:00
set -euo pipefail
source "${PROJECT_DIR:-/gpfs/work4/0/prjs1784/publicdata_osmoadaptation}/scripts/config.sh"

BATCH=$(batch_name "${1:?usage: run.sbatch batch_NN [extra nextflow options]}")
shift
B=$DL_ROOT/$BATCH            # downloaded FASTQ files, manifest
D=$RES_ROOT/$BATCH           # osmoflow output
fail_marker "$BATCH" run

[ -f "$B/manifest.tsv" ] || { echo "no batch at $B" >&2; exit 2; }
[ -d "$OSMO_DB" ]        || { echo "no osmo_refdb release at $OSMO_DB" >&2; exit 2; }
[ -f "$RES_ROOT/$BATCH/state/cleaned" ] && { echo "$BATCH was already cleaned up (FASTQs removed)" >&2; exit 2; }

mkdir -p "$D"
log=$(job_log); [ -n "$log" ] && ln -sf "$log" "$D/nextflow.${SLURM_JOB_ID}.out"
echo "run $BATCH  osmo_db: $OSMO_DB  job: ${SLURM_JOB_ID:--}  $(date '+%F %T')"

# 1. samplesheet from the downloaded files
"$RSCRIPT" "$PIPE/osmoflow_samplesheet.R" "$B"

# 2. stop on missing or incomplete files
missing=$(awk -F'\t' '$7 == "file missing or incomplete"' "$B/samplesheet_excluded.tsv" | wc -l)
if [ "$missing" -gt 0 ]; then
  echo "$missing FASTQ files missing or incomplete (see $B/samplesheet_excluded.tsv)" >&2
  if [ "${ALLOW_INCOMPLETE:-0}" != 1 ]; then
    echo "resubmit the download, or submit with ALLOW_INCOMPLETE=1 to leave them out" >&2
    exit 1
  fi
  echo "ALLOW_INCOMPLETE=1: running without them" >&2
fi
cp "$B/samplesheet_osmoflow.csv" "$D/samplesheet.csv"   # what this run used

# 3. osmoflow
set +u   # conda's activate scripts use unset variables
source ~/miniforge3/etc/profile.d/conda.sh
conda activate "$NXF_CONDA_ENV"
set -u

cd "$D"
nextflow run "$OSMOFLOW" \
  -profile snellius \
  -work-dir "$(work_dir_of "$BATCH")" \
  --input "$D/samplesheet.csv" \
  --outdir "$D/out" \
  --osmo_db "$OSMO_DB" \
  --fastp \
  --readcounts \
  --perform_runmerging \
  --subsamplelevel 10000000 \
  -resume \
  "$@"

mark "$BATCH" ran "$(tail -n +2 "$D/samplesheet.csv" | cut -d, -f1 | sort -u | wc -l) samples"
