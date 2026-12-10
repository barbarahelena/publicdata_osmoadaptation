#!/usr/bin/env bash
# Check that osmoflow profiled every sample of a batch: the gate before cleanup.
# Deletes nothing.
#
#   scripts/02_pipeline/check_batch.sh batch_NN      (or: scripts/batch.sh check NN)
#
# Passes when
#   1. the last nextflow run in results/cmd_results/<batch> ended OK, and started after
#      samplesheet.csv was written (so it ran on that samplesheet)
#   2. every sample in samplesheet.csv, and no other, is a column of every merged
#      profile table (out/profile/profile_*.tsv) and appears in profile_read_sources.tsv
#      (required: profile_unit_{raw_count,rpm}.tsv; the gene-level profile_<column>.tsv
#      are checked when present: osmoflow writes them only with --profile_gene_matrices)
#   3. every sample has a non-empty <sample>.gene_counts.tsv and <sample>.unit_counts.tsv
#   4. every sample has a 'final' read count in out/readcounts/readcounts.csv
#   5. out/pipeline_info/osmoflow_software_versions.yml exists, and out/ holds no
#      symlinks (they would point into the work dir that cleanup removes)
# Also reports, without failing, the manifest samples that are not in the samplesheet
# (all their runs excluded) and the excluded files by reason.
#
# Writes results/cmd_results/<batch>/check_report.txt. Exit status 0 = pass.
set -uo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/../config.sh"

BATCH=$(batch_name "${1:?usage: check_batch.sh batch_NN}") || exit 2
B=$DL_ROOT/$BATCH
D=$RES_ROOT/$BATCH
O=$D/out
REPORT=$D/check_report.txt
[ -d "$D" ] || { echo "no results for $BATCH at $D" >&2; exit 1; }

tmp=$(mktemp -d); trap 'rm -rf "$tmp"' EXIT
nfail=0
say()  { echo "$*" | tee -a "$REPORT"; }
ok()   { say "ok    $*"; }
fail() { say "FAIL  $*"; nfail=$((nfail + 1)); }
info() { say "info  $*"; }
# first few entries of a list file, comma-separated
some() { head -n 5 "$1" | paste -sd, -; }

: > "$REPORT"
say "check $BATCH  $(date '+%F %T')"

if [ ! -s "$D/samplesheet.csv" ]; then
  fail "no samplesheet.csv in $D (osmoflow not run?)"
  say "RESULT FAIL ($nfail)"; exit 1
fi
tail -n +2 "$D/samplesheet.csv" | cut -d, -f1 | sort -u > "$tmp/sheet"
n=$(wc -l < "$tmp/sheet")
info "$n samples in samplesheet.csv"

# 1. last nextflow run
hist=$D/.nextflow/history
if [ -s "$hist" ]; then
  IFS=$'\t' read -r started _dur runname status _ < <(tail -n 1 "$hist")
  if [ "$status" = OK ]; then ok "last nextflow run ($runname, $started) ended OK"
  else fail "last nextflow run ($runname, $started) status: ${status:-running?}"; fi
  if [ "$(stat -c %Y "$D/samplesheet.csv")" -gt "$(date -d "$started" +%s)" ]; then
    fail "samplesheet.csv is newer than the last nextflow run: rerun osmoflow"
  fi
else
  fail "no nextflow history in $D/.nextflow"
fi

# 2. merged profile tables
tables=("$O"/profile/profile_*.tsv)
for req in profile_unit_raw_count.tsv profile_unit_rpm.tsv profile_read_sources.tsv; do
  [ -s "$O/profile/$req" ] || fail "missing $O/profile/$req"
done
for f in "${tables[@]}"; do
  [ -f "$f" ] || continue
  t=$(basename "$f")
  if [ "$t" = profile_read_sources.tsv ]; then
    awk -F'\t' 'NR > 1 {print $1}' "$f" | sort -u > "$tmp/cols"
  else
    head -n 1 "$f" | tr -d '\r' | tr '\t' '\n' | tail -n +2 | sort -u > "$tmp/cols"
  fi
  comm -23 "$tmp/sheet" "$tmp/cols" > "$tmp/miss"
  comm -13 "$tmp/sheet" "$tmp/cols" > "$tmp/extra"
  if [ -s "$tmp/miss" ] || [ -s "$tmp/extra" ]; then
    fail "$t: $(wc -l < "$tmp/miss") samples missing ($(some "$tmp/miss")), $(wc -l < "$tmp/extra") not in samplesheet ($(some "$tmp/extra"))"
  else
    ok "$t: all $n samples"
  fi
done

# 3. per-sample profile files
while read -r s; do
  for k in gene_counts unit_counts; do
    [ -s "$O/profile/$s/$s.$k.tsv" ] || echo "$s.$k.tsv"
  done
done < "$tmp/sheet" > "$tmp/nofile"
if [ -s "$tmp/nofile" ]; then fail "$(wc -l < "$tmp/nofile") per-sample profile files missing or empty ($(some "$tmp/nofile"))"
else ok "per-sample gene and unit counts for all $n samples"; fi

# 4. read counts
rc=$O/readcounts/readcounts.csv
if [ -s "$rc" ]; then
  awk -F, '$2 == "final" {print $1}' "$rc" | sort -u > "$tmp/rc"
  comm -23 "$tmp/sheet" "$tmp/rc" > "$tmp/miss"
  if [ -s "$tmp/miss" ]; then fail "readcounts.csv: no final count for $(wc -l < "$tmp/miss") samples ($(some "$tmp/miss"))"
  else ok "readcounts.csv: final read count for all $n samples"; fi
else
  fail "missing $rc"
fi

# 5. versions, no symlinks
[ -s "$O/pipeline_info/osmoflow_software_versions.yml" ] \
  && ok "software versions written" || fail "missing out/pipeline_info/osmoflow_software_versions.yml"
nlink=$(find "$O" -type l 2>/dev/null | wc -l)
[ "$nlink" -eq 0 ] && ok "no symlinks in out/" || fail "$nlink symlinks in out/ (would break when the work dir is removed)"

# information only: samples and files left out of the samplesheet
if [ -s "$B/manifest.tsv" ]; then
  tail -n +2 "$B/manifest.tsv" | cut -f2 | sort -u > "$tmp/man"
  comm -23 "$tmp/man" "$tmp/sheet" > "$tmp/lost"
  info "$(wc -l < "$tmp/man") samples in manifest; not profiled (all runs excluded): $(wc -l < "$tmp/lost")$([ -s "$tmp/lost" ] && echo " ($(some "$tmp/lost"))")"
fi
if [ -s "$B/samplesheet_excluded.tsv" ]; then
  tail -n +2 "$B/samplesheet_excluded.tsv" | cut -f7 | sort | uniq -c | while read -r c r; do
    info "excluded files: $c  $r"
  done
fi

if [ "$nfail" -eq 0 ]; then say "RESULT PASS  $n samples"; exit 0
else say "RESULT FAIL  $nfail problems"; exit 1; fi
