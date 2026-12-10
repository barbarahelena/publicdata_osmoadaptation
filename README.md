# Osmoadaptation profiling of public gut metagenomes

curatedMetagenomicData samples → FASTQ from ENA → osmoflow profiles, in batches of ~1 TB
on Snellius, with storage kept bounded.

## Layout

```
scripts/
  batch.sh                 driver: submit / status / check / rm-work
  config.sh                paths and settings shared by the driver and the jobs
  00_explore/              curatedMD.R (looking around in the metadata)
  01_prepare/              select_cmd_samples.R, select_download_set.R, ena_batches.R
  02_pipeline/             the per-batch stages, run as Slurm jobs
    download.sbatch          1. FASTQs from ENA (download_batch.sh), staging partition
    run.sbatch               2. samplesheet (osmoflow_samplesheet.R) + osmoflow, rome
    clean.sbatch             3. check (check_batch.sh), then remove FASTQs + work dir, staging
  03_analysis/             osmogenes vs covariates, sodium, fiber, diversity, BP, Table 1 (pixi tasks)
results/                   not in git
  cmd_download/batch_NN/   manifest.tsv, samplesheets, fastq/ (removed after the check)
  cmd_results/batch_NN/    out/ (osmoflow), state/, check_report.txt
  cmd_results/logs/        Slurm logs (<stage>_batch_NN.<jobid>.out), batches.tsv
```

## Preparing the batches (once)

```
pixi run ena-batches       # select_download_set.R, then ena_batches.R -> results/cmd_download/batch_NN/
```

## Running the batches

```
scripts/batch.sh submit all          # or: scripts/batch.sh submit 03 04
scripts/batch.sh status
```

Per batch, three jobs that wait on each other (`afterok`):

1. **download**: FASTQs to `results/cmd_download/batch_NN/fastq/`, size and md5 checked,
   three attempts.
2. **run**: samplesheet from the downloaded files, then osmoflow (`-resume`), with its
   work dir in `/scratch-shared/bverhaar/osmoflow_batch_NN_work`.
3. **clean**: `check_batch.sh` must pass (every sample in the samplesheet has a profile;
   see the script header for the full list). Then it removes the batch's FASTQs and work dir.

Storage stays bounded because at most `--parallel N` batches (default 2) are on disk at
once: the download of a batch waits for the batch N places ahead to be cleaned. Clean jobs
already queued count, so you can run `submit` again later and the limit still holds.

When a stage fails, its batch keeps all its files, and every job waiting on it is
cancelled. That includes the downloads queued behind it, so nothing piles up. `status`
shows the failed stage and its log. Fix the problem, then run `submit` again: each batch
restarts at its first unfinished stage (`--from download|run|clean` to override).

* Files ENA no longer serves: `ALLOW_INCOMPLETE=1 scripts/batch.sh submit --from run NN`
  runs osmoflow without them. They are listed in `samplesheet_excluded.tsv`.
* Another reference release: `OSMO_DB=/path/to/release scripts/batch.sh submit ...`
* Check a batch without removing anything: `scripts/batch.sh check NN`
* Leftover work dirs from other osmoflow runs: `scripts/batch.sh rm-work DIR...`

Every finished or failed stage is appended to `results/cmd_results/logs/batches.tsv`.
