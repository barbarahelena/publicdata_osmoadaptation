#!/usr/bin/env Rscript
# Sodium intake vs osmoadaptation genes, ecologically: between countries and, within
# China, between provinces.
#
# Input:  results/osmo_covariates/samples.tsv, nacl_gene_sets.tsv, spearman.tsv  (osmo_covariates.R)
#         results/cmd_download/samples_selected.tsv  (cMD 'location' for YeZ_2018)
#         data/sodium_intake_country.csv              (24-h urine where available, else IHME 2019)
#         data/sodium_gdd_country.csv                 (GDD 2018 dietary sodium; scripts/01_prepare/gdd_intake.R)
#         data/potassium_gdd_country.csv              (GDD 2018 potassium; same script)
#         data/energy_fao_country.csv                 (FAO energy supply 2018; scripts/01_prepare/fao_energy.R)
#         data/sodium_china_provinces.csv             (provincial 24-h urinary sodium)
#         data/china_study_province.csv               (province of each Chinese study)
# Output: results/osmo_covariates/
#   sodium_country.tsv     per country: sodium, n, median and adjusted mean of every outcome
#   sodium_province.tsv    the same per Chinese province
#   sodium_spearman.tsv    Spearman rho per outcome and subset (countries, or Chinese provinces)
#   figures/sodium_sets.pdf      NaCl sets vs sodium, one point per country
#   figures/sodium_sets_gdd.pdf  the same with GDD 2018 sodium
#   figures/sodium_sets_nak.pdf  the same with the GDD sodium-to-potassium ratio
#   figures/sodium_sets_k.pdf    the same with GDD potassium on its own
#   figures/sodium_sets_energy.pdf  the same with FAO dietary energy supply
#   figures/sodium_china.pdf     NaCl sets vs sodium, one point per Chinese province
#   figures/sodium_heatmap.pdf   rho per gene and subset
#
# Sodium is the same for everyone in a country (or province), so the unit of analysis is
# the country (province), not the sample. Values per unit:
#   median     median of the outcome (log10 RPM; the ratio as is)
#   adjusted   mean residual of the standardised outcome after age, BMI, sex, read length
#              and depth, fitted on all samples (income is not adjusted for)
#
# Country sodium (data/sodium_intake_country.csv), one rule for every country, set before
# the values were looked at: a national estimate of adult 24-h urinary sodium (a nationally
# representative survey, or a pooled national estimate of 24-h urine studies) with
# fieldwork from 2010 onwards, as the arithmetic mean (mmol x 23 = mg), not corrected for
# non-urinary losses; the most recent if several. Spot urine, dietary methods, and
# regional or single-town studies do not count. Countries without one keep the IHME 2019
# estimate (WHO 2023 report, Annex 1). The table gives the source per country and why;
# the IHME value of every country is kept as sodium_ihme. As a sensitivity analysis China
# also gets a location-matched value: the mean provincial sodium over its profiled samples.
# A second sensitivity source is the Global Dietary Database 2018 (dietary surveys, adults
# 20-74), which is energy-standardised to 2000 kcal/day: sodium density of the diet, not
# absolute intake. From GDD also the molar sodium-to-potassium ratio, (Na mg / 23) /
# (K mg / 39.1); energy standardisation cancels out of it. It has no UI (the GDD draws
# are not available). GDD has no energy intake, so energy is FAO dietary energy supply
# (kcal/person/day, 2018): food supply, not intake, and without a UI.
#
# Country subsets use only countries with >= MIN_COUNTRY_N samples (as the maps): main; IHME
# for all countries; GDD for all countries; GDD Na/K ratio; GDD potassium; FAO energy supply; China location-matched; high-income countries only. 'All countries, any n'
# is the sensitivity analysis without that minimum. Province subsets: all provinces with a
# value; provinces with >= MIN_N samples. In China a province is mostly one study, so
# province and study (and read length) cannot be separated.
#
#   Rscript scripts/03_analysis/osmo_sodium.R [results/osmo_covariates]

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(purrr)
  library(ggplot2)
  library(ggrepel)
})

args <- commandArgs(TRUE)
DIR  <- if (length(args) >= 1) args[1] else "results/osmo_covariates"
META <- "results/cmd_download/samples_selected.tsv"
FIG  <- file.path(DIR, "figures")
MIN_N <- 5           # provinces
MIN_COUNTRY_N <- 50  # countries (same minimum as the maps)
MMOL_NA <- 23  # mg sodium per mmol
MMOL_K <- 39.1 # mg potassium per mmol
# cMD 'location' spellings -> province
LOCATION_PROVINCE <- c(Zejiang = "Zhejiang", Xian = "Shaanxi", Lintong = "Shaanxi",
                       Hanzhong = "Shaanxi", Neimenggu = "Inner Mongolia")

d    <- read_tsv(file.path(DIR, "samples.tsv"), show_col_types = FALSE)
sets <- read_tsv(file.path(DIR, "nacl_gene_sets.tsv"), show_col_types = FALSE)
outcomes <- unique(read_tsv(file.path(DIR, "spearman.tsv"), show_col_types = FALSE)$outcome)

# ---- provinces of the Chinese samples ------------------------------------------
prov_na <- read_csv("data/sodium_china_provinces.csv", show_col_types = FALSE)
study_prov <- read_csv("data/china_study_province.csv", show_col_types = FALSE)
loc <- read_tsv(META, show_col_types = FALSE, guess_max = 1e5) %>% select(sample_id, location)
d <- d %>%
  left_join(loc, by = "sample_id") %>%
  left_join(study_prov %>% select(study_name, study_province = province), by = "study_name") %>%
  mutate(province = case_when(country != "CHN" ~ NA_character_,
                              !is.na(study_province) ~ study_province,
                              .default = coalesce(unname(LOCATION_PROVINCE[location]), location))) %>%
  left_join(prov_na %>% select(province, province_sodium = sodium_mg_d), by = "province")
unmapped <- d %>% filter(country == "CHN", is.na(province)) %>% distinct(study_name)
if (nrow(unmapped)) stop("Chinese studies without a province: ", paste(unmapped$study_name, collapse = ", "))

# ---- country sodium ----------------------------------------------------------------
china_local <- with(filter(d, country == "CHN", !is.na(province_sodium)), mean(province_sodium))
sodium <- read_csv("data/sodium_intake_country.csv", show_col_types = FALSE) %>%
  transmute(country = country_code, sodium = sodium_mg_d, sodium_lo = lower, sodium_hi = upper,
            sodium_source = value_source, sodium_ihme = ihme_mg_d) %>%
  mutate(sodium_china_local = ifelse(country == "CHN", china_local, sodium)) %>%
  left_join(read_csv("data/sodium_gdd_country.csv", show_col_types = FALSE) %>%
              select(country = country_code, sodium_gdd = sodium_mg_d, sodium_gdd_lo = lower,
                     sodium_gdd_hi = upper), by = "country") %>%
  left_join(read_csv("data/potassium_gdd_country.csv", show_col_types = FALSE) %>%
              select(country = country_code, potassium_gdd = potassium_mg_d, potassium_gdd_lo = lower,
                     potassium_gdd_hi = upper), by = "country") %>%
  mutate(sodium_gdd_nak = (sodium_gdd / MMOL_NA) / (potassium_gdd / MMOL_K)) %>%
  left_join(read_csv("data/energy_fao_country.csv", show_col_types = FALSE) %>%
              select(country = country_code, energy_fao = energy_kcal_d), by = "country")
stopifnot(!anyDuplicated(sodium$country), sodium$sodium_source %in% c("24-h urine", "IHME"))
URINE_COUNTRIES <- sort(sodium$country[sodium$sodium_source == "24-h urine"])
SODIUM_SRC <- sprintf("Sodium: national 24-h urinary sodium for %s; IHME 2019 estimates for the other countries.",
                      paste(URINE_COUNTRIES, collapse = ", "))
miss <- setdiff(unique(d$country), sodium$country[!is.na(sodium$sodium_gdd_nak) & !is.na(sodium$energy_fao)])
if (length(miss)) stop("no sodium (or GDD sodium/potassium) value for: ", paste(miss, collapse = ", "))

# ---- adjusted outcomes (one model per outcome, all samples) -------------------------
logt <- function(x) log10(x + min(x[x > 0]) / 2)
y_of <- function(o) if (o == "nacl_ratio") d[[o]] else logt(d[[o]])
z <- function(x) as.numeric(scale(x))
cov_df <- d %>% transmute(age_z = z(age), BMI_z = z(BMI), male, read_length_z = z(read_length),
                          log10_reads_z = z(log10_reads))
# depth is left out when it does not vary (cutoff at the 10M subsample size)
if (sd(d$log10_reads) == 0) cov_df$log10_reads_z <- NULL
long <- map_dfr(outcomes, function(o) {
  y <- y_of(o)
  tibble(sample_id = d$sample_id, outcome = o, y = y, res = resid(lm(z(y) ~ ., data = cov_df)))
}) %>% left_join(d %>% select(sample_id, study_name, country, income, province, province_sodium),
                 by = "sample_id")

country_vals <- long %>%
  group_by(country, income, outcome) %>%
  summarise(n = n(), median = median(y), adjusted = mean(res), .groups = "drop") %>%
  left_join(sodium, by = "country")
write_tsv(country_vals, file.path(DIR, "sodium_country.tsv"))
country_main <- filter(country_vals, n >= MIN_COUNTRY_N)
SMALL <- sort(unique(country_vals$country[country_vals$n < MIN_COUNTRY_N]))
SMALL_TXT <- if (length(SMALL)) sprintf("Countries with < %d samples left out: %s.", MIN_COUNTRY_N, paste(SMALL, collapse = ", ")) else ""

province_vals <- long %>% filter(country == "CHN") %>%
  group_by(province, sodium = province_sodium, outcome) %>%
  summarise(n = n(), studies = paste(sort(unique(study_name)), collapse = ", "),
            median = median(y), adjusted = mean(res), .groups = "drop")
write_tsv(province_vals, file.path(DIR, "sodium_province.tsv"))

# ---- Spearman ---------------------------------------------------------------------
# each subset: which table, which rows, which sodium column
subsets <- list(
  "Countries with n >= 50"    = list(country_main, function(x) TRUE, "sodium"),
  "IHME for all countries"    = list(country_main, function(x) TRUE, "sodium_ihme"),
  "GDD for all countries"     = list(country_main, function(x) TRUE, "sodium_gdd"),
  "GDD Na/K ratio"            = list(country_main, function(x) TRUE, "sodium_gdd_nak"),
  "GDD potassium"             = list(country_main, function(x) TRUE, "potassium_gdd"),
  "FAO energy supply"         = list(country_main, function(x) TRUE, "energy_fao"),
  "China location-matched"    = list(country_main, function(x) TRUE, "sodium_china_local"),
  "High income only"          = list(country_main, function(x) x$income == "High", "sodium"),
  "All countries, any n"      = list(country_vals, function(x) TRUE, "sodium"),
  "Chinese provinces"         = list(province_vals, function(x) !is.na(x$sodium), "sodium"),
  "Chinese provinces, n >= 5" = list(province_vals, function(x) !is.na(x$sodium) & x$n >= MIN_N, "sodium"))
sp <- expand_grid(outcome = outcomes, subset = names(subsets), value = c("median", "adjusted")) %>%
  mutate(res = pmap(list(outcome, subset, value), function(o, s, v) {
    def <- subsets[[s]]
    x <- def[[1]] %>% filter(outcome == o)
    x <- x[def[[2]](x), ]
    t <- suppressWarnings(cor.test(x[[v]], x[[def[[3]]]], method = "spearman"))
    tibble(rho = unname(t$estimate), p = t$p.value, n_units = nrow(x))
  })) %>% unnest(res) %>%
  group_by(subset, value) %>% mutate(q = p.adjust(p, "BH")) %>% ungroup()
write_tsv(sp, file.path(DIR, "sodium_spearman.tsv"))

# ---- figures -----------------------------------------------------------------------
src <- readLines("scripts/03_analysis/osmo_covariates_plots.R")
i <- grep("^theme_Publication <- function", src); j <- i + which(src[(i + 1):length(src)] == "}")[1]
eval(parse(text = src[i:j]))
theme_set(theme_Publication())
INC <- c("High", "Upper-middle", "Lower-middle", "Low")
INC_COL <- c(High = "#fcd39f", `Upper-middle` = "#f4a259", `Lower-middle` = "#d9480f", Low = "#7a1f05")
save <- function(p, name, w, h) ggsave(file.path(FIG, paste0(name, ".pdf")), p, width = w, height = h, bg = "white")
set_lab <- c(nacl_up = "Osmotolerant set", nacl_down = "Osmosensitive set", nacl_ratio = "log2 osmotolerant / osmosensitive")
# Spearman text for inside each panel (adjusted values), one line per subset
rho_text <- function(subs) {
  sp %>% filter(outcome %in% names(set_lab), value == "adjusted", subset %in% subs) %>%
    mutate(subset = factor(subset, subs),
           shown = recode(as.character(subset), `Countries with n >= 50` = "",
                          `Chinese provinces` = "All provinces: ",
                          `Chinese provinces, n >= 5` = "Provinces with n >= 5: ")) %>%
    arrange(subset) %>%
    group_by(outcome) %>%
    summarise(label = paste(sprintf("  %srho = %+.2f, p = %.2g (n = %d)", shown, rho, p, n_units),
                            collapse = "\n"), .groups = "drop") %>%
    mutate(outcome = factor(set_lab[outcome], set_lab))
}
# room above the data for the text
TOP_ROOM <- expansion(mult = c(0.06, 0.28))

# countries
cv <- country_main %>% filter(outcome %in% names(set_lab)) %>%
  mutate(outcome = factor(set_lab[outcome], set_lab), income = factor(income, INC))
p <- ggplot(cv, aes(sodium, adjusted)) +
  geom_hline(yintercept = 0, colour = "grey70") +
  geom_errorbar(aes(xmin = sodium_lo, xmax = sodium_hi), width = 0, colour = "grey70", orientation = "y") +
  geom_point(aes(size = n, fill = income), shape = 21, colour = "black", stroke = 0.4) +
  geom_text_repel(aes(label = country), size = 2.8, min.segment.length = 0.2, segment.colour = "grey60",
                  max.overlaps = Inf, seed = 1) +
  scale_fill_manual(values = INC_COL, name = NULL, drop = FALSE) +
  geom_text(data = rho_text("Countries with n >= 50"), aes(label = label), x = -Inf, y = Inf,
            hjust = 0, vjust = 1.4, size = 3.2, inherit.aes = FALSE) +
  scale_size_area(max_size = 7, name = "Samples") +
  scale_y_continuous(expand = TOP_ROOM) +
  facet_wrap(~ outcome, scales = "free_y") +
  labs(x = "Sodium intake (mg/day, 95% interval)", y = "Country mean (SD, adjusted)",
       title = "NaCl-model gene sets vs country sodium intake",
       caption = paste("One point per country.", SODIUM_SRC,
                       "\nAdjusted for age, BMI, sex, read length and depth (not income). Spearman across countries.", SMALL_TXT)) +
  guides(fill = guide_legend(override.aes = list(size = 4)))
save(p, "sodium_sets", 13, 5.5)

# the same with GDD 2018 sodium, and with the GDD sodium-to-potassium ratio
gdd_plot <- function(subset_name, x, lo, hi, xlab, title, src, name) {
  txt <- sp %>% filter(outcome %in% names(set_lab), value == "adjusted", subset == subset_name) %>%
    transmute(outcome = factor(set_lab[outcome], set_lab),
              label = sprintf("  rho = %+.2f, p = %.2g (n = %d)", rho, p, n_units))
  p <- ggplot(cv, aes(.data[[x]], adjusted)) +
    geom_hline(yintercept = 0, colour = "grey70")
  if (!is.null(lo))
    p <- p + geom_errorbar(aes(xmin = .data[[lo]], xmax = .data[[hi]]), width = 0, colour = "grey70", orientation = "y")
  p <- p +
    geom_point(aes(size = n, fill = income), shape = 21, colour = "black", stroke = 0.4) +
    geom_text_repel(aes(label = country), size = 2.8, min.segment.length = 0.2, segment.colour = "grey60",
                    max.overlaps = Inf, seed = 1) +
    scale_fill_manual(values = INC_COL, name = NULL, drop = FALSE) +
    geom_text(data = txt, aes(label = label), x = -Inf, y = Inf,
              hjust = 0, vjust = 1.4, size = 3.2, inherit.aes = FALSE) +
    scale_size_area(max_size = 7, name = "Samples") +
    scale_y_continuous(expand = TOP_ROOM) +
    facet_wrap(~ outcome, scales = "free_y") +
    labs(x = xlab, y = "Country mean (SD, adjusted)", title = title,
         caption = paste("One point per country.", src,
                         "\nAdjusted for age, BMI, sex, read length and depth (not income). Spearman across countries.", SMALL_TXT)) +
    guides(fill = guide_legend(override.aes = list(size = 4)))
  save(p, name, 13, 5.5)
}
GDD_SRC <- "Global Dietary Database 2018, adults 20-74, from dietary surveys, energy-standardised to 2000 kcal/day."
gdd_plot("GDD for all countries", "sodium_gdd", "sodium_gdd_lo", "sodium_gdd_hi",
         "Dietary sodium (mg per 2000 kcal/day, 95% UI)",
         "NaCl-model gene sets vs country sodium intake, Global Dietary Database",
         paste("Sodium:", GDD_SRC), "sodium_sets_gdd")
gdd_plot("GDD Na/K ratio", "sodium_gdd_nak", NULL, NULL,
         "Sodium-to-potassium ratio (molar)",
         "NaCl-model gene sets vs country sodium-to-potassium ratio, Global Dietary Database",
         paste("Na/K: molar ratio of GDD sodium and potassium;", GDD_SRC), "sodium_sets_nak")
gdd_plot("GDD potassium", "potassium_gdd", "potassium_gdd_lo", "potassium_gdd_hi",
         "Dietary potassium (mg per 2000 kcal/day, 95% UI)",
         "NaCl-model gene sets vs country potassium intake, Global Dietary Database",
         paste("Potassium:", GDD_SRC), "sodium_sets_k")
gdd_plot("FAO energy supply", "energy_fao", NULL, NULL,
         "Dietary energy supply (kcal/person/day)",
         "NaCl-model gene sets vs country energy supply, FAO",
         "Energy: FAOSTAT Food Balances 2018, daily calorie supply per person (food supply, not intake).",
         "sodium_sets_energy")

# the ratio panel on its own
cr <- filter(cv, outcome == set_lab[["nacl_ratio"]])
p <- ggplot(cr, aes(sodium, adjusted)) +
  geom_hline(yintercept = 0, colour = "grey70") +
  geom_errorbar(aes(xmin = sodium_lo, xmax = sodium_hi), width = 0, colour = "grey70", orientation = "y") +
  geom_point(aes(size = n, fill = income), shape = 21, colour = "black", stroke = 0.4) +
  geom_text_repel(aes(label = country), size = 3, min.segment.length = 0.2, segment.colour = "grey60",
                  max.overlaps = Inf, seed = 1) +
  geom_text(data = filter(rho_text("Countries with n >= 50"), outcome == set_lab[["nacl_ratio"]]),
            aes(label = label), x = -Inf, y = Inf, hjust = 0, vjust = 1.4, size = 3.5, inherit.aes = FALSE) +
  scale_fill_manual(values = INC_COL, name = NULL, drop = FALSE) +
  scale_size_area(max_size = 7, name = "Samples") +
  scale_y_continuous(expand = expansion(mult = c(0.06, 0.15))) +
  labs(x = "Sodium intake (mg/day)",
       y = "log2 ratio osmotolerant / osmosensitive genes\n(country mean, SD, adjusted)",
       caption = paste("One point per country; horizontal bars: 95% interval of sodium intake.",
                       sprintf("\nSodium: national 24-h urine for %s; IHME 2019 otherwise.",
                               paste(URINE_COUNTRIES, collapse = ", ")),
                       "\nAdjusted for age, BMI, sex, read length and depth.", paste0("\n", SMALL_TXT))) +
  guides(fill = guide_legend(override.aes = list(size = 4), order = 1),
         size = guide_legend(order = 2)) +
  theme(legend.box = "vertical", plot.caption = element_text(size = 8, colour = "grey30"))
save(p, "sodium_ratio", 6.5, 6)

# Chinese provinces
pv <- province_vals %>% filter(outcome %in% names(set_lab), !is.na(sodium)) %>%
  mutate(outcome = factor(set_lab[outcome], set_lab), lab = paste0(province, "\n(", studies, ")"))
p <- ggplot(pv, aes(sodium, adjusted)) +
  geom_hline(yintercept = 0, colour = "grey70") +
  geom_point(aes(size = n), shape = 21, fill = INC_COL[["Upper-middle"]], colour = "black", stroke = 0.4) +
  geom_text_repel(aes(label = lab), size = 2.6, lineheight = 0.85, min.segment.length = 0.2,
                  segment.colour = "grey60", max.overlaps = Inf, seed = 1) +
  geom_text(data = rho_text(c("Chinese provinces", "Chinese provinces, n >= 5")), aes(label = label),
            x = -Inf, y = Inf, hjust = 0, vjust = 1.25, size = 3.2, lineheight = 0.95, inherit.aes = FALSE) +
  scale_size_area(max_size = 7, name = "Samples") +
  scale_x_continuous(expand = expansion(mult = 0.15)) +
  scale_y_continuous(expand = expansion(mult = c(0.06, 0.38))) +
  facet_wrap(~ outcome, scales = "free_y") +
  labs(x = "Provincial sodium intake (mg/day, 24-h urine)", y = "Province mean (SD, adjusted)",
       title = "NaCl-model gene sets vs provincial sodium intake, China",
       caption = paste("One point per province (studies in brackets); province mostly equals study.",
                       "Sodium: Tan et al. 2019 (2010s), Zhejiang: Du et al. 2019.",
                       "\nAdjusted as for the countries. Provinces without a 24-h urine value left out:",
                       paste(unique(province_vals$province[is.na(province_vals$sodium)]), collapse = ", "))) +
  theme(legend.position = "bottom")
save(p, "sodium_china", 13, 5.5)

# rho heatmap over genes and subsets (adjusted values)
grp <- function(u) {
  s <- sets %>% filter(unit == u)
  if (!nrow(s) || u %in% c("osmo_sum", "nacl_up", "nacl_down", "nacl_ratio", "nacl_up_all", "nacl_down_all"))
    return("Sums")
  ifelse(s$direction == "osmotolerant", "Osmotolerant", "Osmosensitive")
}
pretty <- c(osmo_sum = "All genes", nacl_up = "Osmotolerant set", nacl_down = "Osmosensitive set",
            nacl_ratio = "log2 osmotolerant / osmosensitive", nacl_up_all = "Osmotolerant, all genes", nacl_down_all = "Osmosensitive, all genes")
sodium_heatmap <- function(val, name) {
  hm <- sp %>% filter(value == val) %>%
    mutate(group = factor(map_chr(outcome, grp), c("Sums", "Osmotolerant", "Osmosensitive")),
           rank = match(outcome, c(names(pretty), sets$unit)),
           outcome = reorder(outcome, -rank),
           subset_lab = paste0(subset, "\n(", n_units, ")"),
           subset_lab = factor(subset_lab, unique(subset_lab[order(match(subset, names(subsets)))])),
           level = factor(ifelse(grepl("^Chinese", subset), "Provinces", "Countries"), c("Countries", "Provinces")),
           label = ifelse(q < 0.05, sprintf("%+.2f", rho), ""))
  p <- ggplot(hm, aes(subset_lab, outcome, fill = rho)) +
    geom_tile(colour = "white", linewidth = 0.6) +
    geom_text(aes(label = label), size = 3) +
    scale_fill_gradient2(low = "#257de0", mid = "#efefef", high = "#ec4647", limits = c(-1, 1), name = "rho") +
    guides(fill = guide_colourbar(barwidth = unit(6, "cm"), title.vjust = 0.8)) +
    scale_y_discrete(labels = function(x) ifelse(x %in% names(pretty), pretty[x], x)) +
    facet_grid(group ~ level, scales = "free", space = "free", switch = "y") +
    labs(x = NULL, y = NULL, title = sprintf("Sodium intake vs %s country and province means", val),
         caption = paste("Spearman across countries or Chinese provinces (number in brackets).",
                         "Values shown where FDR q < 0.05 within a subset.",
                         sprintf("\nCountry sodium: national 24-h urine for %s, IHME 2019 otherwise;",
                                 paste(URINE_COUNTRIES, collapse = ", ")),
                         "'IHME for all countries' uses IHME throughout;",
                         "\n'GDD for all countries': Global Dietary Database 2018, adults 20-74, dietary sodium per 2000 kcal/day;",
                         "'GDD Na/K ratio': molar sodium-to-potassium ratio from GDD; 'GDD potassium': GDD potassium on its own;",
                         "\n'FAO energy supply': FAO dietary energy supply 2018 (kcal/person/day).",
                         sprintf("Country subsets: >= %d samples, except 'All countries, any n'.", MIN_COUNTRY_N),
                         "\nChina location-matched: mean provincial value of its samples.",
                         "Genes ordered by NaCl-model importance.")) +
    theme(panel.grid = element_blank(), panel.grid.major = element_blank(),
          strip.placement = "outside", strip.text.y.left = element_text(angle = 0, size = 8.5),
          axis.text.x = element_text(angle = 30, hjust = 1, size = 10))
  save(p, name, 10, 8.5)
}
sodium_heatmap("adjusted", "sodium_heatmap")

cat("24-h urine instead of IHME:\n")
print(as.data.frame(sodium %>% filter(sodium_source == "24-h urine") %>%
                      select(country, sodium, sodium_ihme)), row.names = FALSE)
cat(sprintf("China location-matched: %d mg/day\n", round(china_local)))
cat("countries:", n_distinct(country_vals$country), " provinces with a value:",
    n_distinct(province_vals$province[!is.na(province_vals$sodium)]), "\n")
print(sp %>% filter(outcome %in% names(set_lab), value != "median") %>%
        select(outcome, subset, value, rho, p) %>%
        pivot_wider(names_from = value, values_from = c(rho, p)) %>%
        mutate(across(where(is.numeric), ~ signif(.x, 2))) %>%
        arrange(outcome, match(subset, names(subsets))), n = 50)
