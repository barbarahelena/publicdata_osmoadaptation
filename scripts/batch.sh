#!/usr/bin/env bash
# Run the download batches through Slurm, keeping storage bounded:
#
#   download (FASTQ from ENA) -> run (samplesheet + osmoflow) -> clean (check, then
#   remove the batch's FASTQs and nextflow work dir)
#
# Each stage is a job that starts only when the previous one succeeded
# (afterok); when a stage fails, every job waiting on it is cancelled and its batch
# keeps its files, so a failure never removes data and never lets downloads pile up.
#
# Usage
#   scripts/batch.sh submit [options] 03 04 ... | all
#       Queue the stages for these batches ('all': every batch not cleaned yet). Each
#       batch starts at the first stage not done yet (state in results/cmd_results/<batch>/state/).
#       --from download|run|clean   start at this stage instead
#       --parallel N    batches on disk at once (default MAX_PARALLEL=$MAX_PARALLEL): a batch's
#                       download waits until the batch N places ahead is cleaned. Clean jobs
#                       already queued count, so later submits respect the limit too.
#       --dry-run       print what would be submitted
#       -- ARGS         extra nextflow options for the run stage
#   scripts/batch.sh status            stage, queued jobs and disk use of every batch
#   scripts/batch.sh check 03          run the completeness check now (removes nothing)
#   scripts/batch.sh rm-work DIR...    remove other osmoflow work dirs under $WORK_ROOT
#                                      (e.g. trial runs), as a job
#
# Environment passed on to the jobs: OSMO_DB, ALLOW_INCOMPLETE=1 (run without FASTQs
# that could not be downloaded; use with --from run), DL_JOBS, IO_PARTITION.
# Logs: results/cmd_results/logs/<stage>_<batch>.<jobid>.out; every finished stage is
# also appended to results/cmd_results/logs/batches.tsv.
set -euo pipefail
source "$(dirname "$(readlink -f "${BASH_SOURCE[0]}")")/config.sh"
mkdir -p "$LOG_DIR"

die() { echo "error: $*" >&2; exit 1; }
STAGES=(download run clean)

# "<jobid> <name> <state>" for my jobs
my_jobs() { squeue -u "$USER" -h -o "%i %j %T" 2>/dev/null || true; }
jobs_of() { my_jobs | awk -v b="$1" '$2 ~ "_"b"$" {print $2 ":" $3 "(" $1 ")"}' | paste -sd' ' -; }

first_todo() {
  local s=$RES_ROOT/$1/state h=$RES_ROOT/$1/.nextflow/history
  if   [ -f "$s/cleaned" ];    then echo none
  elif [ -f "$s/ran" ];        then echo clean
  # run before this state tracking existed: the last nextflow run ended OK
  elif [ -s "$h" ] && [ "$(tail -n 1 "$h" | cut -f4)" = OK ]; then echo clean
  elif [ -f "$s/downloaded" ]; then echo run
  else echo download; fi
}

all_batches() { for d in "$DL_ROOT"/batch_*/; do basename "$d"; done; }

# ---- submit ------------------------------------------------------------------
cmd_submit() {
  local from="" par=$MAX_PARALLEL dry=0 names=() nfargs=()
  while [ $# -gt 0 ]; do
    case "$1" in
      --from) from=$2; shift 2
              [[ " ${STAGES[*]} " == *" $from "* ]] || die "--from must be one of: ${STAGES[*]}" ;;
      --parallel) par=$2; shift 2; [[ $par =~ ^[1-9][0-9]*$ ]] || die "--parallel needs a number" ;;
      --dry-run) dry=1; shift ;;
      --) shift; nfargs=("$@"); break ;;
      all) names+=($(all_batches)); shift ;;
      -*) die "unknown option $1" ;;
      *) names+=("$(batch_name "$1")"); shift ;;
    esac
  done
  [ ${#names[@]} -gt 0 ] || die "no batches given (e.g. scripts/batch.sh submit 03 04, or all)"

  # what to submit per batch; batches already on disk go first (they hold space already)
  local b s ondisk=() fresh=()
  declare -A start
  for b in "${names[@]}"; do
    [ -f "$DL_ROOT/$b/manifest.tsv" ] || die "no manifest for $b"
    [ -n "${start[$b]:-}" ] && continue
    s=${from:-$(first_todo "$b")}
    if [ "$s" = none ]; then echo "skip $b: already cleaned"; continue; fi
    if [ -n "$(jobs_of "$b")" ]; then echo "skip $b: has jobs queued: $(jobs_of "$b")"; continue; fi
    start[$b]=$s
    if [ "$s" = download ]; then fresh+=("$b"); else ondisk+=("$b"); fi
  done

  # clean jobs already queued: the batches on disk now
  local inflight=($(my_jobs | awk '$2 ~ /^clean_batch_/ {print $1}' | sort -n))

  sub() {  # sub NAME SCRIPT DEP [args...] -> prints job id
    local name=$1 script=$2 dep=$3; shift 3
    local a=(--parsable -J "$name" -o "$LOG_DIR/%x.%j.out")
    case "$script" in download.sbatch|clean.sbatch) a+=(-p "$IO_PARTITION") ;; esac
    [ -n "$dep" ] && a+=(--dependency="afterok:$dep" --kill-on-invalid-dep=yes)
    if [ "$dry" = 1 ]; then
      echo "  sbatch ${a[*]} $PIPE/$script $*" >&2; echo "<$name>"
    else
      sbatch "${a[@]}" "$PIPE/$script" "$@" | cut -d';' -f1
    fi
  }

  local dep jd jr jc
  for b in "${ondisk[@]}" "${fresh[@]}"; do
    s=${start[$b]}; dep=""; jd=""; jr=""
    if [ "$s" = download ] && [ ${#inflight[@]} -ge "$par" ]; then
      dep=${inflight[$((${#inflight[@]} - par))]}
    fi
    [ "$dry" = 0 ] && rm -f "$RES_ROOT/$b/state/"*.failed
    if [ "$s" = download ]; then jd=$(sub "download_$b" download.sbatch "$dep" "$b"); dep=$jd; fi
    if [ "$s" != clean ];   then jr=$(sub "run_$b" run.sbatch "$dep" "$b" "${nfargs[@]}"); dep=$jr; fi
    jc=$(sub "clean_$b" clean.sbatch "$dep" "$b")
    inflight+=("$jc")
    printf '%s  from %-8s  download %-9s run %-9s clean %s\n' "$b" "$s" "${jd:--}" "${jr:--}" "$jc"
  done
  [ "$dry" = 1 ] && echo "(dry run: nothing submitted)"
  return 0
}

# ---- status ------------------------------------------------------------------
cmd_status() {
  local b st stage when f fq gb wd tot=0
  printf '%-9s %-12s %-17s %8s %-5s %s\n' batch stage since fastq_GB work jobs
  for b in $(all_batches); do
    st=$RES_ROOT/$b/state; stage=-; when=-
    for s in downloaded ran checked cleaned; do
      [ -f "$st/$s" ] && { stage=$s; when=$(cut -f1 "$st/$s" | cut -c1-16); }
    done
    for f in "$st"/*.failed; do
      [ -f "$f" ] && { stage="$(basename "$f" .failed)!FAIL"; when=$(cut -f1 "$f" | cut -c1-16); }
    done
    gb=0; fq=$DL_ROOT/$b/fastq
    [ -d "$fq" ] && gb=$(du -sb "$fq" | awk '{printf "%.0f", $1/1e9}')
    tot=$((tot + gb))
    wd=-; [ -d "$(work_dir_of "$b")" ] && wd=yes
    [ "$gb" = 0 ] && gb=-
    printf '%-9s %-12s %-17s %8s %-5s %s\n' "$b" "$stage" "$when" "$gb" "$wd" "$(jobs_of "$b")"
  done
  echo
  echo "FASTQ on work4: $tot GB"
  local other
  other=$(ls -d "$WORK_ROOT"/osmoflow_*_work 2>/dev/null | grep -Ev '/osmoflow_batch_[0-9]+_work$' || true)
  [ -n "$other" ] && echo "other osmoflow work dirs (scripts/batch.sh rm-work ...):" && sed 's/^/  /' <<<"$other"
  myquota 2>/dev/null | awk '/@wstor_scratch1/ {f=1; next} f && /%/ {print "scratch quota:", $0; n++} n == 2 {exit}' || true
  for f in "$RES_ROOT"/batch_*/state/*.failed; do
    [ -f "$f" ] && echo "failed: $(basename "$(dirname "$(dirname "$f")")") $(basename "$f" .failed): $(cut -f2- "$f")"
  done
  return 0
}

# ---- rm-work -----------------------------------------------------------------
cmd_rm_work() {
  [ $# -gt 0 ] || die "usage: scripts/batch.sh rm-work DIR..."
  local d dirs=() q="" b root
  root=$(readlink -m "$WORK_ROOT")   # /scratch-shared is a symlink
  for d in "$@"; do
    d=$(readlink -m "$d")
    case "$d" in "$root"/osmoflow_*_work) ;; *) die "not an osmoflow work dir under $WORK_ROOT: $d" ;; esac
    [ -d "$d" ] || die "no such dir: $d"
    if [[ $(basename "$d") =~ ^osmoflow_(batch_[0-9]+)_work$ ]]; then
      b=${BASH_REMATCH[1]}
      [ -f "$RES_ROOT/$b/state/checked" ] || die "$b has not passed its check; use submit --from clean $b"
      [ -z "$(jobs_of "$b")" ] || die "$b has jobs queued: $(jobs_of "$b")"
    fi
    dirs+=("$d"); q+=" $(printf '%q' "$d")"
  done
  sbatch --parsable -p "$IO_PARTITION" -c 1 --mem 2G -t 12:00:00 -J rm_work \
    -o "$LOG_DIR/%x.%j.out" --wrap "set -e; for d in$q; do
      echo \"removing \$d  \$(date '+%T')\"; rm -rf --one-file-system -- \"\$d\"
      printf '%s\t-\trm-work\t%s\t%s\n' \"\$(date '+%F %T')\" \"\$SLURM_JOB_ID\" \"\$d\" >> $(printf '%q' "$LOG_DIR/batches.tsv")
    done; echo done" | cut -d';' -f1 | sed "s/^/submitted rm_work job /"
  printf '  %s\n' "${dirs[@]}"
}

case "${1:-}" in
  submit)  shift; cmd_submit "$@" ;;
  status)  shift; cmd_status ;;
  check)   shift; bash "$PIPE/check_batch.sh" "$(batch_name "${1:?usage: scripts/batch.sh check NN}")" ;;
  rm-work) shift; cmd_rm_work "$@" ;;
  *) sed -n '2,/^set -euo/p' "$0" | sed '$d' | sed 's/^# \{0,1\}//'; exit 1 ;;
esac
