#!/usr/bin/env Rscript
# Table 1: characteristics of the samples in the osmogene covariate analysis, overall and by
# World Bank income group of the country, plus one row per study (supplementary table).
#
# Input:  results/osmo_covariates/samples.tsv          (the analysed samples, after depth filters)
#         results/cmd_download/samples_selected.tsv    (curatedMetagenomicData metadata)
# Output: results/table_one/
#   table_one.tsv          overall + per income group; median [IQR] or n (%)
#   table_one_studies.tsv  per study: country, income, n, age, sex, BMI, depth, Shannon
#
#   Rscript scripts/03_analysis/table_one.R [samples.tsv] [samples_selected.tsv] [outdir]

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(purrr)
})

args <- commandArgs(TRUE)
SAMPLES <- if (length(args) >= 1) args[1] else "results/osmo_covariates/samples.tsv"
META    <- if (length(args) >= 2) args[2] else "results/cmd_download/samples_selected.tsv"
OUT     <- if (length(args) >= 3) args[3] else "results/table_one"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

INCOME_LEVELS <- c("High", "Upper-middle", "Lower-middle", "Low")

d <- read_tsv(SAMPLES, show_col_types = FALSE, guess_max = 1e5) %>%
  left_join(read_tsv(META, show_col_types = FALSE, guess_max = 1e5) %>%
              select(sample_id, disease, sequencing_platform),
            by = "sample_id") %>%
  mutate(income = factor(income, INCOME_LEVELS),
         female = gender == "female",
         # cMD "disease" lists the conditions of a control sample (all samples are study controls)
         any_condition = !is.na(disease) & disease != "healthy",
         hypertension = grepl("hypertension", disease),
         diabetes = grepl("T2D|diabetes", disease),
         novaseq = sequencing_platform == "IlluminaNovaSeq",
         reads_m = reads_profiled / 1e6)
if (anyNA(d$income)) stop("samples without an income group")

# ---- formatting -------------------------------------------------------------
med_iqr <- function(x, digits = 1) {
  x <- x[!is.na(x)]
  if (!length(x)) return("")
  q <- quantile(x, c(.5, .25, .75), names = FALSE)
  f <- function(v) formatC(v, format = "f", digits = digits, big.mark = ",")
  sprintf("%s [%s–%s]", f(q[1]), f(q[2]), f(q[3]))
}
n_pct <- function(x) {
  x <- x[!is.na(x)]
  if (!length(x)) return("")
  sprintf("%s (%.1f)", format(sum(x), big.mark = ","), 100 * mean(x))
}
n_missing <- function(x) sum(is.na(x))

# one column of the table
describe <- function(g) {
  c("Samples, n"                         = format(nrow(g), big.mark = ","),
    "Studies, n"                         = as.character(n_distinct(g$study_name)),
    "Countries, n"                       = as.character(n_distinct(g$country)),
    "Age, years"                         = med_iqr(g$age, 0),
    "Female sex"                         = n_pct(g$female),
    "BMI, kg/m²"                         = med_iqr(g$BMI),
    "Non-westernized"                    = n_pct(g$non_westernized == "yes"),
    "Any reported condition"             = n_pct(g$any_condition),
    "  Hypertension"                     = n_pct(g$hypertension),
    "  Diabetes"                         = n_pct(g$diabetes),
    "Illumina NovaSeq (vs HiSeq)"        = n_pct(g$novaseq),
    "Median read length, bp"             = med_iqr(g$read_length, 0),
    "Profiled reads, millions"           = med_iqr(g$reads_m),
    "Shannon diversity (MetaPhlAn SGB)"  = med_iqr(g$shannon, 2))
}

# ---- table 1 ----------------------------------------------------------------
groups <- c(list(Overall = d), split(d, d$income, drop = TRUE))
tab <- map(groups, describe)
t1 <- tibble(characteristic = names(tab[[1]]), !!!map(tab, unname))
names(t1)[-1] <- sprintf("%s (n = %s)", names(groups), map_chr(groups, ~ format(nrow(.x), big.mark = ",")))
write_tsv(t1, file.path(OUT, "table_one.tsv"))

# missing values, so the notes under the table are complete
miss <- d %>% summarise(across(c(age, female, BMI, disease, sequencing_platform, read_length, shannon), n_missing))
if (any(unlist(miss) > 0)) {
  cat("missing values (excluded from the summaries above):\n")
  print(miss)
}

# ---- per study ---------------------------------------------------------------
st <- d %>%
  group_by(study_name) %>%
  summarise(country = paste(sort(unique(country)), collapse = ", "),
            income = paste(sort(unique(as.character(income))), collapse = ", "),
            non_westernized = n_pct(non_westernized == "yes"),
            n = n(),
            age = med_iqr(age, 0),
            female = n_pct(female),
            BMI = med_iqr(BMI),
            any_condition = n_pct(any_condition),
            platform = paste(sort(unique(sequencing_platform)), collapse = ", "),
            read_length = med_iqr(read_length, 0),
            reads_profiled_m = med_iqr(reads_m),
            shannon = med_iqr(shannon, 2),
            income_rank = min(match(income, INCOME_LEVELS)),
            .groups = "drop") %>%
  arrange(income_rank, study_name) %>%
  select(-income_rank)
write_tsv(st, file.path(OUT, "table_one_studies.tsv"))

print(as.data.frame(t1), right = FALSE, row.names = FALSE)
cat("\nwritten to", OUT, "\n")
