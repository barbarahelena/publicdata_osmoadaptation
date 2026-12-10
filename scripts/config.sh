# Paths and settings shared by scripts/batch.sh and the stage jobs in scripts/02_pipeline/.
# Sourced, not run. Values already set in the environment win (e.g. OSMO_DB=... scripts/batch.sh ...).

: "${PROJECT_DIR:=/gpfs/work4/0/prjs1784/publicdata_osmoadaptation}"
export PROJECT_DIR

PIPE=$PROJECT_DIR/scripts/02_pipeline
DL_ROOT=$PROJECT_DIR/results/cmd_download        # batch_NN/{manifest.tsv,fastq/}
RES_ROOT=$PROJECT_DIR/results/cmd_results       # batch_NN/{out/,state/,check_report.txt}
LOG_DIR=$RES_ROOT/logs                          # slurm logs, batches.tsv (history of every stage)
WORK_ROOT=/scratch-shared/bverhaar              # nextflow work dirs: osmoflow_batch_NN_work
RSCRIPT=$PROJECT_DIR/.pixi/envs/default/bin/Rscript

OSMOFLOW=/gpfs/work4/0/prjs1784/pipelines/osmoflow/main.nf
: "${OSMO_DB:=/gpfs/work4/0/prjs1784/data/osmo_refdb/releases/v11}"
NXF_CONDA_ENV=nextflow
export NXF_VER=26.10.0                          # osmoflow needs >= 26.10.0; the env's launcher is 25.10.3
export NXF_SINGULARITY_CACHEDIR=$WORK_ROOT/sif

: "${IO_PARTITION:=staging}"  # partition for the download and cleanup jobs (scripts/batch.sh passes it)
: "${DL_JOBS:=4}"        # parallel downloads per batch (ENA throttles above ~8)
: "${MAX_PARALLEL:=2}"    # batches on disk at once; ~1 TB FASTQ (work4) + ~1-1.5 TB work dir (scratch) each

# batch_name 3 | 03 | batch_03  ->  batch_03
batch_name() {
  local n=${1#batch_}
  [[ $n =~ ^[0-9]+$ ]] || { echo "not a batch: $1" >&2; return 1; }
  printf 'batch_%02d\n' "$((10#$n))"
}

work_dir_of() { echo "$WORK_ROOT/osmoflow_${1}_work"; }

# mark BATCH STAGE NOTE...: record a finished stage (results/cmd_results/BATCH/state/STAGE)
mark() {
  local b=$1 s=$2; shift 2
  local now; now=$(date '+%F %T')
  mkdir -p "$RES_ROOT/$b/state" "$LOG_DIR"
  printf '%s\tjob %s\t%s\n' "$now" "${SLURM_JOB_ID:--}" "$*" > "$RES_ROOT/$b/state/$s"
  rm -f "$RES_ROOT/$b/state/"*.failed     # a stage that succeeds supersedes earlier failures
  printf '%s\t%s\t%s\t%s\t%s\n' "$now" "$b" "$s" "${SLURM_JOB_ID:--}" "$*" >> "$LOG_DIR/batches.tsv"
}

# fail_marker BATCH STAGE: on a non-zero exit, record STAGE.failed with the job and its log
fail_marker() {
  _FM_BATCH=$1 _FM_STAGE=$2
  trap '_rc=$?; if [ "$_rc" -ne 0 ]; then
          mkdir -p "$RES_ROOT/$_FM_BATCH/state" "$LOG_DIR"
          printf "%s\tjob %s\texit %s\t%s\n" "$(date "+%F %T")" "${SLURM_JOB_ID:--}" "$_rc" "$(job_log)" \
            > "$RES_ROOT/$_FM_BATCH/state/$_FM_STAGE.failed"
          printf "%s\t%s\t%s\t%s\t%s\n" "$(date "+%F %T")" "$_FM_BATCH" "$_FM_STAGE.failed" "${SLURM_JOB_ID:--}" "exit $_rc" \
            >> "$LOG_DIR/batches.tsv"
        fi' EXIT
}

# path of this job's slurm log
job_log() {
  [ -n "${SLURM_JOB_ID:-}" ] || return 0
  scontrol show job -o "$SLURM_JOB_ID" 2>/dev/null | grep -o 'StdOut=[^ ]*' | cut -d= -f2
}
