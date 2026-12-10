#!/usr/bin/env Rscript
# Alpha diversity (MetaPhlAn) and the osmoadaptation genes. Runs after osmo_covariates.R and
# uses its samples.tsv, so the depth filter, covariates and NaCl gene sets are the same; that
# script also computes the diversity (from batch*/combined_table.txt; all MetaPhlAn samples in
# its alpha.tsv).
#
# Input:  results/osmo_covariates/samples.tsv, lm_adjusted.tsv (for the list of modelled outcomes)
# Output: results/osmo_diversity/
#   samples.tsv               samples with a MetaPhlAn profile (covariates + genes + diversity)
#   diversity_covariates.tsv  diversity ~ covariates (standardised betas)
#   spearman.tsv              unadjusted rho, every outcome x {Shannon, richness}
#   lm_diversity.tsv          outcome ~ diversity + covariates: the diversity beta per outcome
#   income_diversity.tsv      income-group effects on each outcome without and with adjustment
#                             for Shannon or richness, all fitted on this same subset
#
# Diversity is at SGB level (t__ rows; bacteria, archaea and eukaryotes), with the
# UNCLASSIFIED fraction left out and the rest renormalised to 1. Shannon uses natural logs.
# MetaPhlAn ran on the same 10M-read subsample as osmoflow, so the profiled depth (the depth
# covariate in every model, as in osmo_covariates.R) is also MetaPhlAn's input depth.
#
#   Rscript scripts/03_analysis/osmo_diversity.R [osmo_covariates_dir] [outdir]

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(purrr)
})

args <- commandArgs(TRUE)
COV  <- if (length(args) >= 1) args[1] else "results/osmo_covariates"
OUT  <- if (length(args) >= 2) args[2] else "results/osmo_diversity"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

INCOME_LEVELS <- c("High", "Upper-middle", "Lower-middle", "Low")
DIV <- c(shannon = "Shannon", richness = "Richness")

# ---- join with the osmogene samples ------------------------------------------
cov <- read_tsv(file.path(COV, "samples.tsv"), show_col_types = FALSE, guess_max = 1e5)
outcomes <- unique(read_tsv(file.path(COV, "lm_adjusted.tsv"), show_col_types = FALSE)$outcome)
d <- cov %>%
  filter(!is.na(shannon)) %>%
  mutate(income = droplevels(factor(income, INCOME_LEVELS)))
write_tsv(d, file.path(OUT, "samples.tsv"))

# ---- models (same coding as osmo_covariates.R) ----------------------------------
z <- function(x) as.numeric(scale(x))
logt <- function(x) log10(x + min(x[x > 0]) / 2)
y_of <- function(o, dd) if (o == "nacl_ratio") dd[[o]] else logt(dd[[o]])
# depth is left out when it does not vary (cutoff at the 10M subsample size)
BASE <- paste0("age_z + BMI_z + male + income + read_length_z", if (sd(d$log10_reads) > 0) " + log10_reads_z")
dz <- d %>% mutate(age_z = z(age), BMI_z = z(BMI), read_length_z = z(read_length),
                   log10_reads_z = z(log10_reads), shannon_z = z(shannon), richness_z = z(richness))

fit <- function(y, rhs) {
  m <- lm(as.formula(paste("y ~", rhs)), data = mutate(dz, y = z(y)))
  ci <- suppressMessages(confint(m))
  s <- summary(m)$coefficients
  tibble(term = rownames(s), beta = s[, 1], lo = ci[, 1], hi = ci[, 2], p = s[, 4]) %>%
    filter(term != "(Intercept)")
}

# diversity itself against the covariates
div_cov <- map_dfr(names(DIV), ~ fit(d[[.x]], BASE) %>% mutate(diversity = .x)) %>%
  mutate(term = sub("_z$", "", term)) %>% select(diversity, term, beta, lo, hi, p)
write_tsv(div_cov, file.path(OUT, "diversity_covariates.tsv"))

# unadjusted Spearman
sp <- expand_grid(outcome = outcomes, diversity = names(DIV)) %>%
  mutate(res = map2(outcome, diversity, function(o, dv) {
    t <- suppressWarnings(cor.test(d[[o]], d[[dv]], method = "spearman", exact = FALSE))
    tibble(rho = unname(t$estimate), p = t$p.value)
  })) %>% unnest(res) %>% mutate(q = p.adjust(p, "BH"))
write_tsv(sp, file.path(OUT, "spearman.tsv"))

# outcome ~ diversity + covariates (Shannon and richness in separate models)
lmd <- expand_grid(outcome = outcomes, diversity = names(DIV)) %>%
  mutate(res = map2(outcome, diversity, function(o, dv) {
    fit(y_of(o, d), paste0(dv, "_z + ", BASE)) %>% filter(term == paste0(dv, "_z"))
  })) %>% unnest(res) %>% select(-term) %>% mutate(q = p.adjust(p, "BH"))
write_tsv(lmd, file.path(OUT, "lm_diversity.tsv"))

# income effects: does adjusting for diversity change them?
adjust <- c(none = BASE, shannon = paste("shannon_z +", BASE), richness = paste("richness_z +", BASE))
inc <- expand_grid(outcome = outcomes, adjustment = names(adjust)) %>%
  mutate(res = map2(outcome, adjustment, function(o, a) {
    fit(y_of(o, d), adjust[[a]]) %>% filter(startsWith(term, "income"))
  })) %>% unnest(res) %>%
  mutate(contrast = paste(sub("^income", "", term), "vs high")) %>%
  select(outcome, adjustment, contrast, beta, lo, hi, p)
write_tsv(inc, file.path(OUT, "income_diversity.tsv"))

# ---- summary ------------------------------------------------------------------
if (!nrow(d)) stop("no sample in ", COV, "/samples.tsv has a MetaPhlAn profile")
cat(sprintf("%d of %d samples have a MetaPhlAn profile (%s)\n",
            nrow(d), nrow(cov), paste(sort(unique(d$batch)), collapse = ", ")))
cat(sprintf("%d studies; by income: %s\n", n_distinct(d$study_name),
            paste(names(table(d$income)), table(d$income), collapse = ", ")))
cat(sprintf("Shannon median %.2f (IQR %.2f-%.2f); richness median %.0f (IQR %.0f-%.0f) SGBs\n",
            median(d$shannon), quantile(d$shannon, .25), quantile(d$shannon, .75),
            median(d$richness), quantile(d$richness, .25), quantile(d$richness, .75)))
cat(sprintf("Spearman Shannon vs richness: %.2f\n", cor(d$shannon, d$richness, method = "spearman")))
cat("written to", OUT, "\n")
