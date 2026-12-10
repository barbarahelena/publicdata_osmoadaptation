#!/usr/bin/env Rscript
# Country dietary intake from the Global Dietary Database 2018 (GDD): fiber for
# osmo_fiber.R; sodium and potassium for osmo_sodium.R (the 'GDD' subsets and the
# sodium-to-potassium ratio).
#
#   Rscript scripts/01_prepare/gdd_intake.R [GDD folder]
#
# Input:  data/GDD_FinalEstimates_01102022/, the unzipped GDD 2018 download from the GDD
#         website (an account is needed); the codebook is in the same folder. Read:
#         'Country-level estimates/v34_cnty.csv' (dietary fiber, g/day),
#         'Country-level estimates/v37_cnty.csv' (dietary sodium, mg/day) and
#         'Country-level estimates/v41_cnty.csv' (potassium, mg/day).
# Output: one row per country (all 185 GDD countries)
#         data/fiber_intake_country.csv   fiber_g_d, lower, upper, fiber_all_ages_g_d
#         data/sodium_gdd_country.csv     sodium_mg_d, lower, upper, sodium_all_ages_mg_d
#         data/potassium_gdd_country.csv  potassium_mg_d, lower, upper, potassium_all_ages_mg_d
#
# GDD gives mean intake (column 'median': the 50th percentile of 4000 simulated means)
# with a 95% UI per country, year, 5-year age band, sex, residence and education; 999
# means all levels. GDD intakes come from dietary surveys and are energy-standardised:
# 2000 kcal/day for ages 11-74, 1700 kcal/day for >= 75 (Miller et al. 2022 Lancet Planet
# Health). So the values are per 2000 kcal, a measure of diet composition, not absolute
# intake. For sodium this differs from IHME and 24-h urine, which are absolute.
#
# Rule, the same for both: year 2018; both sexes, all residences, all education levels
# (999); adults 20-74, i.e. the age bands that share the 2000 kcal reference, averaged
# unweighted. The UI bounds are averaged the same way (the band estimates come from one
# model and are strongly correlated, so this approximates the UI of the mean). For fiber,
# population weighting or the GDD all-ages value rank our 17 countries the same
# (Spearman >= 0.99), so the choice does not matter for the rank correlations. The
# all-ages value is kept as *_all_ages_*.

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
})

args <- commandArgs(TRUE)
GDD <- if (length(args) >= 1) args[1] else "data/GDD_FinalEstimates_01102022"
YEAR <- 2018
AGE_MIN <- 20
AGE_MAX <- 74
VARS <- list(
  list(code = 34, name = "dietary fiber", col = "fiber_g_d",   all = "fiber_all_ages_g_d",   digits = 2,
       out = "data/fiber_intake_country.csv"),
  list(code = 37, name = "dietary sodium", col = "sodium_mg_d", all = "sodium_all_ages_mg_d", digits = 0,
       out = "data/sodium_gdd_country.csv"),
  list(code = 41, name = "potassium", col = "potassium_mg_d", all = "potassium_all_ages_mg_d", digits = 0,
       out = "data/potassium_gdd_country.csv"))

for (v in VARS) {
  g <- read_csv(file.path(GDD, "Country-level estimates", sprintf("v%02d_cnty.csv", v$code)),
                show_col_types = FALSE) %>%
    filter(year == YEAR, female == 999, urban == 999, edu == 999)
  stopifnot(all(g$varnum == v$code))

  # age is the band midpoint (22.5 = 20-24 years); 999 = all ages
  adult <- g %>%
    filter(age != 999, age >= AGE_MIN, age <= AGE_MAX) %>%
    group_by(country_code = iso3) %>%
    summarise(n_bands = n(), value = mean(median), lower = mean(lowerci_95),
              upper = mean(upperci_95), .groups = "drop")
  stopifnot(all(adult$n_bands == (AGE_MAX + 1 - AGE_MIN) / 5))
  all_ages <- g %>% filter(age == 999) %>% select(country_code = iso3, all_ages = median)

  out <- adult %>%
    left_join(all_ages, by = "country_code") %>%
    transmute(country_code, value, lower, upper, all_ages,
              year = YEAR, ages = sprintf("%d-%d", AGE_MIN, AGE_MAX),
              source = sprintf("Global Dietary Database 2018 (GDD_FinalEstimates_01102022, v%02d %s); per 2000 kcal/day",
                               v$code, v$name)) %>%
    mutate(across(c(value, lower, upper, all_ages), ~ round(.x, v$digits))) %>%
    rename(!!v$col := value, !!v$all := all_ages) %>%
    arrange(country_code)
  write_csv(out, v$out)
  cat(sprintf("%s: %d countries written to %s\n", v$name, nrow(out), v$out))
}
