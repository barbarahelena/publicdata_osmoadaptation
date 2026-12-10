#!/usr/bin/env Rscript
# Write an osmoflow samplesheet for one download batch, from its manifest.tsv and
# the FASTQ files that were actually downloaded.
#
#   Rscript scripts/02_pipeline/osmoflow_samplesheet.R [batch_dir]   (default results/cmd_download/batch_01)
#
# One row per sequencing run (columns sample,run_accession,fastq_1,fastq_2,fasta);
# run osmoflow with --perform_runmerging so the runs of a sample are merged.
#
# Rules (osmoflow needs all runs of a sample to be either single-end or paired-end):
#   - a run with _1/_2 files is paired-end; an extra unpaired <run>.fastq.gz next to
#     them (orphan reads, ENA's third file) is left out
#   - a run with only <run>.fastq.gz is single-end
#   - a sample with both paired-end and single-end runs keeps only its paired-end runs
#   - a run with a file that is missing or not the size ENA reports is left out
#     (resubmit the download to fix); a sample without runs left is left out
#
# Writes in batch_dir:
#   samplesheet_osmoflow.csv   the samplesheet
#   samplesheet_excluded.tsv   every file left out, and why

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
})

BATCH <- if (length(commandArgs(TRUE))) commandArgs(TRUE)[1] else "results/cmd_download/batch_01"
BATCH <- normalizePath(BATCH)
FQ    <- file.path(BATCH, "fastq")

files <- read_tsv(file.path(BATCH, "manifest.tsv"), show_col_types = FALSE,
                  col_types = cols(bytes = col_double(), .default = col_character())) |>
  mutate(file  = basename(url),
         path  = file.path(FQ, file),
         read  = case_when(grepl("_1\\.f(ast)?q\\.gz$", file) ~ "R1",
                           grepl("_2\\.f(ast)?q\\.gz$", file) ~ "R2",
                           TRUE                               ~ "SE"),
         size  = file.size(path),
         complete = !is.na(size) & size == bytes)

# layout of each run, and of each sample (from its runs)
runs <- files |>
  group_by(sample_id, run_accession) |>
  summarise(layout = if (all(c("R1", "R2") %in% read)) "paired" else "single",
            .groups = "drop") |>
  group_by(sample_id) |>
  mutate(sample_layout = if (any(layout == "paired")) "paired" else "single") |>
  ungroup()

files <- files |>
  left_join(runs, by = c("sample_id", "run_accession")) |>
  mutate(reason = case_when(
    layout == "paired" & read == "SE"   ~ "unpaired orphan reads of a paired-end run",
    layout != sample_layout             ~ "single-end run of a sample with paired-end runs",
    TRUE                                ~ NA_character_))

# a run with any incomplete file (among the files it would use) is left out whole
bad_runs <- files |> filter(is.na(reason), !complete) |> distinct(run_accession)
files <- files |>
  mutate(reason = if_else(is.na(reason) & run_accession %in% bad_runs$run_accession,
                          if_else(complete, "other file of this run is incomplete",
                                  "file missing or incomplete"),
                          reason))

sheet <- files |>
  filter(is.na(reason)) |>
  group_by(sample = sample_id, run_accession) |>
  summarise(fastq_1 = path[read %in% c("R1", "SE")],
            fastq_2 = if (any(read == "R2")) path[read == "R2"] else "",
            .groups = "drop") |>
  mutate(fasta = "") |>
  arrange(sample, run_accession)

lost <- setdiff(unique(files$sample_id), sheet$sample)

write_csv(sheet, file.path(BATCH, "samplesheet_osmoflow.csv"), na = "")
files |>
  filter(!is.na(reason)) |>
  select(sample_id, run_accession, study_name, file, bytes, size, reason) |>
  write_tsv(file.path(BATCH, "samplesheet_excluded.tsv"), na = "")

cat(sprintf("%s: %d samples, %d runs (%d paired-end, %d single-end), %d samples with >1 run\n",
            basename(BATCH), n_distinct(sheet$sample), nrow(sheet),
            sum(sheet$fastq_2 != ""), sum(sheet$fastq_2 == ""),
            sum(table(sheet$sample) > 1)))
cat(sprintf("left out: %d files (see samplesheet_excluded.tsv); samples lost entirely: %s\n",
            sum(!is.na(files$reason)), if (length(lost)) paste(lost, collapse = ", ") else "none"))
print(count(filter(files, !is.na(reason)), reason))
