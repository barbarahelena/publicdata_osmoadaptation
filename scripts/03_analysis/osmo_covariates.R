#!/usr/bin/env Rscript
# Osmoadaptation genes vs host covariates, for whatever batches are profiled so far.
#
# Input:  data/results_profiling/batch*/profile_unit_rpm.tsv
#         results/cmd_download/samples_selected.tsv
#         SHAP importance of the NaCl model (methods paper, v11 release)
# Output: results/osmo_covariates/
#   nacl_gene_sets.tsv       which profiled genes go in the osmotolerant / osmosensitive sums
#   samples.tsv              one row per profiled sample: covariates + per-gene rpm + sums
#   spearman.tsv             unadjusted Spearman rho, every outcome x covariate
#   lm_adjusted.tsv          standardised betas, all covariates in one model
#   prevalence_rare.tsv      presence/absence of rare genes by income group
#   income_loso.tsv          income effects dropping one non-high-income study at a time
#   study_medians.tsv        per-study medians of the sums
#   country_medians.tsv      per-country medians of the sums (for the map)
#   dropped_low_depth.tsv    samples left out for too few profiled reads
#   alpha.tsv                MetaPhlAn alpha diversity of every sample with a profile
#
# Depth is the number of reads osmoflow actually profiled (raw count / rpm * 1e6; the
# pipeline subsamples to 10M), not curatedMetagenomicData's number_reads. Samples below
# MIN_READS profiled reads (2M) are dropped, and this depth is the sequencing-depth
# covariate. Whole studies whose median profiled depth over all their samples is below
# MIN_STUDY_MEDIAN (5M) are dropped too, so shallow studies go out entirely instead of
# being thinned to their deepest samples (which can select on host DNA or biomass).
#
# Outcomes: every gene the profile reports (no NA), and summed rpm of:
#   osmo_sum        all reported genes
#   nacl_up         genes whose copies push the NaCl model's prediction up, among the
#                   model's top TOP_N features (direction_rho > 0; panel E of nacl_tolerance)
#   nacl_down       the same with direction_rho < 0
#   nacl_ratio      log2(nacl_up / nacl_down)
#   nacl_up_all, nacl_down_all   sensitivity: every reported gene, split by sign alone
# The model is per genome (copies -> maximum NaCl of the strain); summing rpm over a set
# measures how much of the community's gene content is of the osmotolerant or osmosensitive kind.
# Genes found in fewer than RARE_PREV of samples are only tested as present/absent.
#
# Shannon diversity (MetaPhlAn SGB level, unclassified excluded, natural log) is one more
# covariate where batch*/combined_table.txt exists. It is not in the main model, which would
# drop every sample without a MetaPhlAn profile; its adjusted beta comes from the main model +
# Shannon, fitted on the samples that have it, and the other covariates' betas stay those of
# the main model on all samples. MetaPhlAn ran on the same 10M-read subsample as osmoflow.
#
#   Rscript scripts/03_analysis/osmo_covariates.R [profiling_dir] [samples_selected.tsv] [outdir] [shap_importance.tsv]

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(purrr)
})

args <- commandArgs(TRUE)
PROF <- if (length(args) >= 1) args[1] else "data/results_profiling"
META <- if (length(args) >= 2) args[2] else "results/cmd_download/samples_selected.tsv"
OUT  <- if (length(args) >= 3) args[3] else "results/osmo_covariates"
SHAP <- if (length(args) >= 4) args[4] else
  "../methodspaper_figures/data/v11/nacl_model/explain/shap_importance.tsv"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

RARE_PREV <- 0.20
MIN_READS <- 2e6         # profiled reads per sample
INCOME_LEVELS <- c("High", "Upper-middle", "Lower-middle", "Low")  # first = reference
TOP_N     <- 15     # model features counted for the main sets (as in panel E)
# model features that the profile reports under another name
FEATURE_UNIT <- c(opu_permease = "opuAB")  # opuBB/opuCB are not reported

# ---- profiles --------------------------------------------------------------
files <- Sys.glob(file.path(PROF, "batch*", "profile_unit_rpm.tsv"))
rpm <- map_dfr(files, function(f) {
  read_tsv(f, show_col_types = FALSE) %>%
    pivot_longer(-unit, names_to = "sample_id", values_to = "rpm") %>%
    mutate(batch = basename(dirname(f)))
})
if (anyDuplicated(distinct(rpm, sample_id, batch)$sample_id))
  stop("a sample is profiled in more than one batch")

# profiled reads per sample, from any gene with a non-zero count
depth <- map_dfr(files, function(f) {
  read_tsv(sub("profile_unit_rpm", "profile_unit_raw_count", f), show_col_types = FALSE) %>%
    pivot_longer(-unit, names_to = "sample_id", values_to = "raw")
}) %>%
  inner_join(rpm, by = c("unit", "sample_id")) %>%
  filter(raw > 0, rpm > 0) %>%
  group_by(sample_id) %>% summarise(reads_profiled = median(raw / rpm * 1e6), .groups = "drop")
if (n_distinct(rpm$sample_id) != nrow(depth)) stop("could not derive depth for every sample")
low <- depth$sample_id[depth$reads_profiled < MIN_READS]
MIN_STUDY_MEDIAN <- 5e6  # median profiled reads per study
depth_study <- depth %>%
  left_join(read_tsv(META, col_select = c(sample_id, study_name), show_col_types = FALSE), by = "sample_id")
shallow_studies <- depth_study %>% group_by(study_name) %>%
  summarise(median_depth = median(reads_profiled), .groups = "drop") %>%
  filter(median_depth < MIN_STUDY_MEDIAN) %>% pull(study_name)
low_study <- setdiff(depth_study$sample_id[depth_study$study_name %in% shallow_studies], low)
low <- c(low, low_study)
rpm <- filter(rpm, !sample_id %in% low)

genes <- rpm %>% group_by(unit) %>% summarise(all_na = all(is.na(rpm)), .groups = "drop") %>%
  filter(!all_na) %>% pull(unit)
rpm <- filter(rpm, unit %in% genes)
stopifnot(!anyNA(rpm$rpm))

prev <- rpm %>% group_by(unit) %>% summarise(prevalence = mean(rpm > 0), .groups = "drop")
common <- prev$unit[prev$prevalence >= RARE_PREV]
rare   <- prev$unit[prev$prevalence <  RARE_PREV]

wide <- rpm %>% select(sample_id, batch, unit, rpm) %>%
  pivot_wider(names_from = unit, values_from = rpm)

# ---- NaCl model gene sets ---------------------------------------------------
shap <- read_tsv(SHAP, show_col_types = FALSE) %>%
  mutate(unit = coalesce(unname(FEATURE_UNIT[feature]), feature),
         top = rank <= TOP_N)
sets <- shap %>% filter(unit %in% genes) %>%
  transmute(unit, model_feature = feature, group, rank, mean_abs_shap, direction_rho, top,
            direction = ifelse(direction_rho > 0, "osmotolerant", "osmosensitive"),
            main_set = case_when(top & direction_rho > 0 ~ "nacl_up",
                                 top & direction_rho < 0 ~ "nacl_down",
                                 .default = NA_character_)) %>%
  arrange(rank)
unmatched <- setdiff(genes, sets$unit)
if (length(unmatched)) stop("reported genes missing from the NaCl model: ", paste(unmatched, collapse = ", "))
write_tsv(sets, file.path(OUT, "nacl_gene_sets.tsv"))
up       <- sets$unit[sets$main_set %in% "nacl_up"]
down     <- sets$unit[sets$main_set %in% "nacl_down"]
up_all   <- sets$unit[sets$direction_rho > 0]
down_all <- sets$unit[sets$direction_rho < 0]

# log10 with a per-gene pseudocount of half the smallest non-zero value
logt <- function(x) log10(x + min(x[x > 0]) / 2)
wide <- wide %>%
  mutate(osmo_sum      = rowSums(across(all_of(genes))),
         nacl_up       = rowSums(across(all_of(up))),
         nacl_down     = rowSums(across(all_of(down))),
         nacl_ratio    = log2(nacl_up / nacl_down),
         nacl_up_all   = rowSums(across(all_of(up_all))),
         nacl_down_all = rowSums(across(all_of(down_all))))

# ---- MetaPhlAn alpha diversity ---------------------------------------------
mpa_files <- Sys.glob(file.path(PROF, "batch*", "combined_table.txt"))
alpha <- map_dfr(mpa_files, function(f) {
  m <- read_tsv(f, skip = 1, show_col_types = FALSE)   # line 1: database version
  s <- setdiff(names(m), "clade_name")
  sgb <- as.matrix(m[grepl("\\|t__", m$clade_name), s])
  p <- sweep(sgb, 2, colSums(sgb), "/")
  tibble(sample_id = s, batch = basename(dirname(f)),
         richness = colSums(sgb > 0),
         shannon = -colSums(ifelse(p > 0, p * log(p), 0)),
         unclassified_pct = unlist(m[m$clade_name == "UNCLASSIFIED", s]))
})
if (!nrow(alpha)) alpha <- tibble(sample_id = character(), batch = character(), richness = integer(),
                                   shannon = numeric(), unclassified_pct = numeric())
if (anyDuplicated(alpha$sample_id)) stop("a sample has MetaPhlAn profiles in more than one batch")
write_tsv(alpha, file.path(OUT, "alpha.tsv"))

# ---- metadata --------------------------------------------------------------
md <- read_tsv(META, show_col_types = FALSE, guess_max = 1e5)
if (nrow(md) < 100 || !"income" %in% names(md)) stop(META, " looks incomplete")

d <- wide %>%
  left_join(depth, by = "sample_id") %>%
  left_join(alpha %>% select(-batch), by = "sample_id") %>%
  left_join(md %>% select(sample_id, study_name, country, income, non_westernized, age,
                          gender, BMI, number_reads, median_read_length),
            by = "sample_id")
missing <- sum(is.na(d$study_name))
if (missing) stop(missing, " profiled samples are not in ", META)

d <- d %>%
  mutate(nonwestern = as.integer(non_westernized == "yes"),
         male = as.integer(gender == "male"),
         income_rank = match(income, INCOME_LEVELS),
         income = factor(income, INCOME_LEVELS),
         log10_reads = log10(reads_profiled),
         read_length = median_read_length)
write_tsv(d, file.path(OUT, "samples.tsv"))
depth %>% filter(sample_id %in% low) %>%
  left_join(md %>% select(sample_id, study_name, non_westernized, number_reads), by = "sample_id") %>%
  mutate(reason = ifelse(sample_id %in% low_study, "study median depth", "sample depth")) %>%
  arrange(reads_profiled) %>% write_tsv(file.path(OUT, "dropped_low_depth.tsv"))

SUMS <- c("osmo_sum", "nacl_up", "nacl_down", "nacl_ratio", "nacl_up_all", "nacl_down_all")
outcomes <- c(SUMS, common)
# income (World Bank group of the country) is the population contrast; westernization is
# not modelled: here it coincides with income (high/upper-middle = westernized).
income_terms <- paste0("income", INCOME_LEVELS[-1])
covars <- c(age = "Age", BMI = "BMI", male = "Male sex",
            income_rank = "Lower income (rank)",
            setNames(paste(INCOME_LEVELS[-1], "vs high"), income_terms), shannon = "Shannon",
            read_length = "Read length", log10_reads = "Sequencing depth")

# ---- unadjusted Spearman ---------------------------------------------------
# with a cutoff at the 10M subsample size every sample has the same depth: leave the covariate out
DEPTH_VARIES <- sd(d$log10_reads) > 0
if (!DEPTH_VARIES) message("profiled depth is the same in every sample; depth covariate left out")
sp_covars <- c("age", "BMI", "male", "income_rank", "shannon", "read_length", if (DEPTH_VARIES) "log10_reads")
sp <- expand_grid(outcome = outcomes, covariate = sp_covars) %>%
  mutate(res = map2(outcome, covariate, function(o, cv) {
    t <- suppressWarnings(cor.test(d[[o]], d[[cv]], method = "spearman", exact = FALSE))
    tibble(rho = unname(t$estimate), p = t$p.value, n = sum(complete.cases(d[[o]], d[[cv]])))
  })) %>% unnest(res) %>%
  mutate(q = p.adjust(p, "BH"), covariate_label = covars[covariate])
write_tsv(sp, file.path(OUT, "spearman.tsv"))

# ---- adjusted linear models -----------------------------------------------
# outcome and continuous covariates standardised, so betas are SD per SD; for sex and
# the income groups (reference: high income) they are SD differences.
z <- function(x) as.numeric(scale(x))
BASE <- paste0("age_z + BMI_z + male + income + read_length_z", if (DEPTH_VARIES) " + log10_reads_z")
fit_lm <- function(o, dd = d, rhs = BASE) {
  dd <- dd %>% mutate(y = z(y_of_dd(o, dd)), age_z = z(age), BMI_z = z(BMI),
                      read_length_z = z(read_length), log10_reads_z = z(log10_reads), shannon_z = z(shannon),
                      income = droplevels(income))
  m <- lm(as.formula(paste("y ~", rhs)), data = dd)
  ci <- suppressMessages(confint(m))
  s <- summary(m)$coefficients
  tibble(term = rownames(s), beta = s[, 1], lo = ci[, 1], hi = ci[, 2], p = s[, 4]) %>%
    filter(term != "(Intercept)")
}
# the ratio is already on a log scale
y_of_dd <- function(o, dd) if (o == "nacl_ratio") dd[[o]] else logt(dd[[o]])

# Shannon: main model + Shannon, on the samples with a MetaPhlAn profile (only its own beta kept)
d_mpa <- filter(d, !is.na(shannon))
adj_shannon <- if (nrow(d_mpa)) map_dfr(outcomes, ~ fit_lm(.x, d_mpa, paste("shannon_z +", BASE)) %>%
                                          filter(term == "shannon_z") %>% mutate(outcome = .x))
adj <- map_dfr(outcomes, ~ fit_lm(.x) %>% mutate(outcome = .x)) %>%
  bind_rows(adj_shannon) %>%
  mutate(covariate = sub("_z$", "", term), covariate_label = covars[covariate],
         q = p.adjust(p, "BH")) %>%
  select(outcome, covariate, covariate_label, beta, lo, hi, p, q)
write_tsv(adj, file.path(OUT, "lm_adjusted.tsv"))

# ---- rare genes: presence by income group ---------------------------------
rare_tab <- map_dfr(rare, function(g) {
  tab <- table(d$income, d[[g]] > 0)
  tibble(gene = g, income = rownames(tab), present = tab[, "TRUE"], n = rowSums(tab),
         p_fisher = fisher.test(tab)$p.value)
})
write_tsv(rare_tab, file.path(OUT, "prevalence_rare.tsv"))

# ---- leave one non-high-income study out ----------------------------------
alt_studies <- sort(unique(d$study_name[d$income != "High"]))
loso <- map_dfr(c("none", alt_studies), function(drop) {
  dd <- filter(d, study_name != drop)
  map_dfr(outcomes, function(o) {
    fit_lm(o, dd) %>% filter(term %in% income_terms) %>% mutate(outcome = o, dropped = drop)
  })
}) %>%
  mutate(covariate = term, covariate_label = covars[term]) %>%
  select(dropped, outcome, covariate, covariate_label, beta, lo, hi, p)
write_tsv(loso, file.path(OUT, "income_loso.tsv"))

# ---- per-study and per-country medians ------------------------------------
st <- d %>% group_by(study_name, country, income, nonwestern) %>%
  summarise(n = n(), across(all_of(SUMS), median),
            read_length = median(read_length), .groups = "drop") %>%
  arrange(nacl_ratio)
write_tsv(st, file.path(OUT, "study_medians.tsv"))
ct <- d %>% group_by(country, income) %>%
  summarise(n = n(), n_studies = n_distinct(study_name), across(all_of(SUMS), median),
            .groups = "drop") %>%
  arrange(nacl_ratio)
write_tsv(ct, file.path(OUT, "country_medians.tsv"))

cat(sprintf("dropped %d samples with < %.0fM profiled reads (see dropped_low_depth.tsv)\n",
            length(low) - length(low_study), MIN_READS / 1e6))
if (length(shallow_studies))
  cat(sprintf("dropped %d more samples from studies with median depth < %.1fM: %s\n", length(low_study),
              MIN_STUDY_MEDIAN / 1e6, paste(sort(shallow_studies), collapse = ", ")))
cat("osmotolerant genes:", paste(up, collapse = ", "), "\nosmosensitive genes:", paste(down, collapse = ", "), "\n")
cat(sprintf("%d samples, %d studies, %d countries; by income: %s\n", nrow(d),
            n_distinct(d$study_name), n_distinct(d$country),
            paste(names(table(d$income)), table(d$income), sep = " ", collapse = ", ")))
cat(sprintf("Shannon: %d of %d samples have a MetaPhlAn profile\n", nrow(d_mpa), nrow(d)))
cat(sprintf("%d genes (%d rare: %s)\n", length(genes), length(rare), paste(rare, collapse = ", ")))
cat("written to", OUT, "\n")
