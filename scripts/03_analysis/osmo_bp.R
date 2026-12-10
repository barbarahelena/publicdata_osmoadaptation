#!/usr/bin/env Rscript
# Blood pressure and the osmoadaptation genes. Runs after osmo_covariates.R and uses its
# samples.tsv, so the depth filter, gene sets and outcome coding are the same.
#
# Blood pressure in curatedMetagenomicData (systolic_p, dyastolic_p [sic], mmHg) is only
# recorded in a few studies. Among the profiled samples these are JieZ_2017, QinJ_2012, ZhuF_2020
# (China) and KeohaneDM_2020 (Ireland), all controls. Two are excluded (EXCLUDE_BP) because their
# BP is coarsely recorded: ZhuF_2020 has 26% of subjects at exactly 120/80, which looks like a
# default rather than a measurement, and every QinJ_2012 value ends in 0 or 5. That leaves
# JieZ_2017 and KeohaneDM_2020. Because they differ in country, income, read length and BP
# protocol, every pooled model has study as a fixed effect: the estimates are within-study
# associations. Antihypertensive treatment is not recorded.
# FengQ_2015 (Austria) has no BP values but lists hypertension as a diagnosis; it is analysed
# on its own.
#
# HELIUS (Amsterdam; Dutch and Surinamese participants, profiled with the same osmoflow units)
# is added as a third BP study, from the HELIUS_VISIT visit only (one sample per person). Its
# genes, sums and depth are derived exactly as in osmo_covariates.R, with the gene sets from
# nacl_gene_sets.tsv. HELIUS records antihypertensive use (AntiHT), so every model carries an
# `antiht` term; in the cMD studies treatment is not recorded and antiht is 0, so with study as a
# fixed effect the term adjusts within HELIUS only. Ethnicity is not adjusted for. Shannon for
# HELIUS comes from its own MetaPhlAn species table (older database than the cMD SGB profiles), so
# Shannon is standardised within study. HELIUS is skipped when HELIUS_DIR does not exist.
#
# Input:  results/osmo_covariates/samples.tsv, lm_adjusted.tsv (for the list of modelled outcomes),
#         nacl_gene_sets.tsv
#         results/cmd_download/samples_selected.tsv (BP and diagnoses)
#         HELIUS_DIR: profile_unit_{rpm,raw_count}.tsv, samplesheet_*.csv (profile column ->
#         sampleID), clinicaldata_long.RDS, shotgun_abundance.RDS
# Output: results/osmo_bp/
#   samples.tsv          samples with systolic and diastolic BP (covariates + genes + BP)
#   lm_bp.tsv            BP ~ gene + covariates + study: mmHg per SD of the gene, per outcome x
#                        {SBP, DBP} x {main, + Shannon}
#   lm_bp_study.tsv      the same model within each study, plus the pooled estimate and the
#                        p for a gene x study interaction (heterogeneity)
#   logit_hypertension.tsv  odds ratio per SD of the gene for BP >= 140/90 (BP studies, + study)
#                        and for diagnosed hypertension in FengQ_2015
#
# Exposure: log10 RPM (ratio: log2), standardised within the analysed subset. Genes with fewer
# than MIN_NONZERO non-zero samples in a subset are skipped there.
# Model: BP ~ gene_z + depth + antiht + study. Age, sex and BMI are deliberately not adjusted for.
#
#   Rscript scripts/03_analysis/osmo_bp.R [osmo_covariates_dir] [samples_selected.tsv] [outdir] [helius_dir]

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(purrr)
})

args <- commandArgs(TRUE)
COV  <- if (length(args) >= 1) args[1] else "results/osmo_covariates"
META <- if (length(args) >= 2) args[2] else "results/cmd_download/samples_selected.tsv"
OUT  <- if (length(args) >= 3) args[3] else "results/osmo_bp"
HELIUS_DIR <- if (length(args) >= 4) args[4] else "../saltbeam_analyses/data/HELIUS"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

MIN_NONZERO <- 20
HT_SBP <- 140; HT_DBP <- 90
HT_STUDY <- "FengQ_2015"   # diagnosed hypertension, no BP values
EXCLUDE_BP <- c("ZhuF_2020", "QinJ_2012")  # 26% at exactly 120/80; all values end in 0 or 5
HELIUS_VISIT <- "follow-up"  # "baseline" or "follow-up"; one sample per person
MIN_READS <- 2e6             # as in osmo_covariates.R

cov <- read_tsv(file.path(COV, "samples.tsv"), show_col_types = FALSE, guess_max = 1e5)
outcomes <- unique(read_tsv(file.path(COV, "lm_adjusted.tsv"), show_col_types = FALSE)$outcome)
sets <- read_tsv(file.path(COV, "nacl_gene_sets.tsv"), show_col_types = FALSE)
md <- read_tsv(META, show_col_types = FALSE, guess_max = 1e5,
               col_select = c(sample_id, systolic_p, dyastolic_p, disease))
d_cmd <- cov %>% left_join(md, by = "sample_id") %>%
  rename(sbp = systolic_p, dbp = dyastolic_p) %>%
  mutate(antiht = 0L)   # not recorded in cMD

# ---- HELIUS ----------------------------------------------------------------------
# Same gene table, depth and sums as osmo_covariates.R; profile columns are fastq names
# (HELIUS.Metagenome.<id>.Fecal.<BA|FU>.NA), the samplesheets map them to the clinical sampleID.
read_helius <- function(dir) {
  long <- function(f, v) read_tsv(file.path(dir, f), show_col_types = FALSE) %>%
    pivot_longer(-unit, names_to = "fastq", values_to = v)
  rpm <- long("profile_unit_rpm.tsv", "rpm") %>% filter(unit %in% sets$unit)
  if (anyNA(rpm$rpm)) stop("HELIUS profile has NA for a gene that is reported in the cMD batches")
  depth <- long("profile_unit_raw_count.tsv", "raw") %>% inner_join(rpm, by = c("unit", "fastq")) %>%
    filter(raw > 0, rpm > 0) %>%
    group_by(fastq) %>% summarise(reads_profiled = median(raw / rpm * 1e6), .groups = "drop")
  xw <- map_dfr(Sys.glob(file.path(dir, "samplesheet_*.csv")), read_csv, show_col_types = FALSE) %>%
    transmute(sample_id = sample, fastq = sub("\\.1\\.fq\\.gz$", "", basename(short_reads_1))) %>%
    distinct()
  up       <- sets$unit[sets$main_set %in% "nacl_up"]
  down     <- sets$unit[sets$main_set %in% "nacl_down"]
  wide <- rpm %>% pivot_wider(names_from = unit, values_from = rpm) %>%
    mutate(osmo_sum      = rowSums(across(all_of(sets$unit))),
           nacl_up       = rowSums(across(all_of(up))),
           nacl_down     = rowSums(across(all_of(down))),
           nacl_ratio    = log2(nacl_up / nacl_down),
           nacl_up_all   = rowSums(across(all_of(sets$unit[sets$direction_rho > 0]))),
           nacl_down_all = rowSums(across(all_of(sets$unit[sets$direction_rho < 0]))))
  # Shannon from the HELIUS MetaPhlAn species table (samples x species, relative abundance in %)
  ab <- readRDS(file.path(dir, "shotgun_abundance.RDS"))
  p <- ab / rowSums(ab)
  alpha <- tibble(sample_id = rownames(ab), shannon = -rowSums(ifelse(p > 0, p * log(p), 0)))
  clin <- readRDS(file.path(dir, "clinicaldata_long.RDS")) %>%
    filter(timepoint == HELIUS_VISIT) %>%
    transmute(sample_id = sampleID, sbp = SBP, dbp = DBP, age = Age, antiht = as.integer(AntiHT == "Yes"))
  wide %>% inner_join(depth, by = "fastq") %>% filter(reads_profiled >= MIN_READS) %>%
    inner_join(xw, by = "fastq") %>% inner_join(clin, by = "sample_id") %>%
    left_join(alpha, by = "sample_id") %>%
    mutate(study_name = "HELIUS", country = "NLD", log10_reads = log10(reads_profiled)) %>%
    select(-fastq)
}
d_helius <- if (dir.exists(HELIUS_DIR)) read_helius(HELIUS_DIR) else {
  message("no HELIUS data at ", HELIUS_DIR, "; BP analysis on cMD only"); NULL }
d_all <- bind_rows(d_cmd, d_helius)

z <- function(x) as.numeric(scale(x))
logt <- function(x) log10(x + min(x[x > 0]) / 2)
x_of <- function(g, dd) if (g == "nacl_ratio") dd[[g]] else logt(dd[[g]])
usable <- function(g, dd) sum(dd[[g]] != 0) >= MIN_NONZERO
# Shannon within study: HELIUS Shannon is from a different MetaPhlAn database
prep <- function(dd) dd %>% mutate(log10_reads_z = z(log10_reads), study_name = factor(study_name)) %>%
  group_by(study_name) %>% mutate(shannon_z = z(shannon)) %>% ungroup()
# depth is left out when it does not vary (cutoff at the 10M subsample size); antiht only
# where someone is treated (HELIUS)
covs <- function(dd) {
  t <- c(if (sd(dd$log10_reads) > 0) "log10_reads_z", if (any(dd$antiht == 1, na.rm = TRUE)) "antiht")
  if (length(t)) paste(t, collapse = " + ") else "1"
}

coefs <- function(m, term, ci_fun = confint.default) {
  s <- summary(m)$coefficients
  ci <- ci_fun(m)
  tibble(beta = s[term, 1], lo = ci[term, 1], hi = ci[term, 2], p = s[term, 4], n = nobs(m))
}
lm_ci <- function(m) suppressMessages(confint(m))

# ---- BP subset -------------------------------------------------------------------
n_excluded <- sum(d_all$study_name %in% EXCLUDE_BP & !is.na(d_all$sbp) & !is.na(d_all$dbp))
d <- d_all %>% filter(!is.na(sbp), !is.na(dbp), !is.na(antiht), !study_name %in% EXCLUDE_BP) %>% prep() %>%
  mutate(hypertension = as.integer(sbp >= HT_SBP | dbp >= HT_DBP))
if (!nrow(d)) stop("no profiled sample has blood pressure")
write_tsv(d, file.path(OUT, "samples.tsv"))
BASE <- covs(d)
BP <- c(sbp = "Systolic", dbp = "Diastolic")
ADJ <- c(main = BASE, shannon = paste(BASE, "+ shannon_z"))
subset_for <- function(a) if (a == "shannon") filter(d, !is.na(shannon)) else d
genes_bp <- keep(outcomes, usable, dd = d)

fit_bp <- function(g, bp, rhs, dd, study_fe = TRUE) {
  dd <- mutate(dd, x = z(x_of(g, dd)), y = dd[[bp]], study_name = droplevels(study_name))
  f <- paste("y ~ x +", rhs, if (study_fe) "+ study_name")
  coefs(lm(as.formula(f), data = dd), "x", lm_ci)
}

lmb <- expand_grid(outcome = genes_bp, bp = names(BP), adjustment = names(ADJ)) %>%
  filter(map2_lgl(outcome, adjustment, ~ usable(.x, subset_for(.y)))) %>%
  mutate(res = pmap(list(outcome, bp, adjustment), function(g, b, a) {
    fit_bp(g, b, ADJ[[a]], subset_for(a))
  })) %>% unnest(res) %>%
  group_by(bp, adjustment) %>% mutate(q = p.adjust(p, "BH")) %>% ungroup()
write_tsv(lmb, file.path(OUT, "lm_bp.tsv"))

# ---- per study and heterogeneity ------------------------------------------------------
studies <- levels(d$study_name)
per_study <- expand_grid(outcome = genes_bp, bp = names(BP), study = c(studies, "Pooled")) %>%
  mutate(res = pmap(list(outcome, bp, study), function(g, b, s) {
    if (s == "Pooled") return(fit_bp(g, b, BASE, d))
    dd <- filter(d, study_name == s)
    if (!usable(g, dd)) return(tibble(beta = NA_real_, lo = NA_real_, hi = NA_real_, p = NA_real_, n = nrow(dd)))
    fit_bp(g, b, covs(dd), dd, study_fe = FALSE)
  })) %>% unnest(res)
p_het <- expand_grid(outcome = genes_bp, bp = names(BP)) %>%
  mutate(p_het = map2_dbl(outcome, bp, function(g, b) {
    dd <- mutate(d, x = z(x_of(g, d)), y = d[[b]])
    f0 <- paste("y ~ x +", BASE, "+ study_name")
    m0 <- lm(as.formula(f0), data = dd)
    m1 <- lm(as.formula(paste(f0, "+ x:study_name")), data = dd)
    anova(m0, m1)$`Pr(>F)`[2]
  }))
per_study <- left_join(per_study, p_het, by = c("outcome", "bp"))
write_tsv(per_study, file.path(OUT, "lm_bp_study.tsv"))

# ---- hypertension (logistic) ----------------------------------------------------------
fit_logit <- function(g, dd, rhs) {
  dd <- mutate(dd, x = z(x_of(g, dd)))
  m <- glm(as.formula(paste("hypertension ~ x +", rhs)), data = dd, family = binomial)
  coefs(m, "x") %>% mutate(across(c(beta, lo, hi), exp), events = sum(dd$hypertension)) %>%
    rename(or = beta)
}
d_feng <- d_all %>% filter(study_name == HT_STUDY) %>% prep() %>%
  mutate(hypertension = as.integer(grepl("hypertension", disease)))
ht_sets <- list(
  measured  = list(dd = d, rhs = paste(BASE, "+ study_name"),
                   label = sprintf("BP >= %d/%d", HT_SBP, HT_DBP)),
  diagnosed = list(dd = d_feng, rhs = covs(d_feng),
                   label = paste("Diagnosed,", HT_STUDY)))
ht <- map_dfr(names(ht_sets), function(k) {
  s <- ht_sets[[k]]
  if (!nrow(s$dd) || n_distinct(s$dd$hypertension) < 2) return(NULL)
  map_dfr(keep(outcomes, usable, dd = s$dd),
          ~ suppressWarnings(fit_logit(.x, s$dd, s$rhs)) %>% mutate(outcome = .x)) %>%
    mutate(definition = k, label = s$label, q = p.adjust(p, "BH"))
}) %>% select(definition, label, outcome, or, lo, hi, p, q, n, events)
write_tsv(ht, file.path(OUT, "logit_hypertension.tsv"))

# ---- summary ------------------------------------------------------------------------
cat(sprintf("%d samples with systolic and diastolic BP, %d studies (%s excluded: %d samples):\n", nrow(d),
            length(studies), paste(EXCLUDE_BP, collapse = ", "), n_excluded))
d %>% group_by(study_name, country) %>%
  summarise(n = n(), sbp = median(sbp), dbp = median(dbp), age = median(age),
            ht = sum(hypertension), tx = sum(antiht), .groups = "drop") %>%
  { cat(sprintf("  %-15s %s  n=%3d  SBP %3.0f  DBP %3.0f  age %2.0f  >= %d/%d: %3d  antihypertensives: %s\n",
                .$study_name, .$country, .$n, .$sbp, .$dbp, .$age, HT_SBP, HT_DBP, .$ht,
                ifelse(.$study_name == "HELIUS", .$tx, "not recorded")), sep = "") }
if (!is.null(d_helius)) cat(sprintf("HELIUS: %s visit, %d with Shannon\n", HELIUS_VISIT,
                                    sum(!is.na(d_helius$shannon))))
cat(sprintf("%s: %d of %d with diagnosed hypertension\n", HT_STUDY, sum(d_feng$hypertension), nrow(d_feng)))
cat(sprintf("%d of %d outcomes have >= %d non-zero samples in the BP subset\n",
            length(genes_bp), length(outcomes), MIN_NONZERO))
lmb %>% filter(adjustment == "main", outcome %in% c("nacl_up", "nacl_down", "nacl_ratio")) %>%
  { cat(sprintf("  %-10s %s: %+.2f mmHg/SD (%.2f to %.2f), p = %.3f\n", .$outcome, .$bp, .$beta,
                .$lo, .$hi, .$p), sep = "") }
cat(sprintf("q < 0.05 (main model): %d of %d\n", sum(lmb$q[lmb$adjustment == "main"] < 0.05),
            sum(lmb$adjustment == "main")))
cat("written to", OUT, "\n")
