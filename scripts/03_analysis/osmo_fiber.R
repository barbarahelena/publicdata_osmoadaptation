#!/usr/bin/env Rscript
# Dietary fiber intake vs osmoadaptation genes, ecologically between countries.
#
# Input:  results/osmo_covariates/samples.tsv, nacl_gene_sets.tsv, spearman.tsv  (osmo_covariates.R)
#         data/fiber_intake_country.csv   (GDD 2018, adults 20-74; scripts/01_prepare/gdd_intake.R)
#         data/sodium_intake_country.csv  (as in osmo_sodium.R; for the fiber-sodium overlap)
# Output: results/osmo_fiber/
#   fiber_country.tsv     per country: fiber, sodium, n, median and adjusted mean of every outcome
#   fiber_spearman.tsv    Spearman rho per outcome and subset
#   figures/fiber_sets.pdf      NaCl sets vs fiber, one point per country
#   figures/fiber_ratio.pdf     the ratio panel on its own
#   figures/fiber_heatmap.pdf   rho per gene and subset
#   figures/fiber_sodium.pdf    fiber vs sodium across the same countries
#
# Fiber is one value per country, so the unit of analysis is the country, not the sample.
# Values per country, as in osmo_sodium.R:
#   median     median of the outcome (log10 RPM; the ratio as is)
#   adjusted   mean residual of the standardised outcome after age, BMI, sex, read length
#              and depth, fitted on all samples (income is not adjusted for)
#
# Country fiber: GDD 2018 (Miller et al. 2022 Nat Food), adults 20-74, with 95% UI, one
# modelled source for every country. GDD standardises intakes to 2000 kcal/day, so this is
# fiber density of the diet (g per 2000 kcal), not absolute intake. National survey values are not mixed in: fiber
# methods (AOAC vs Englyst) differ between countries.
#
# Subsets: countries with >= MIN_COUNTRY_N samples (main); high-income countries only;
# all countries, any n. Fiber and sodium are both ecological and may go together across
# these countries, so their correlation is printed and plotted alongside.
#
#   Rscript scripts/03_analysis/osmo_fiber.R [results/osmo_covariates] [data/fiber_intake_country.csv]

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(purrr)
  library(ggplot2)
  library(ggrepel)
})

args <- commandArgs(TRUE)
DIR   <- if (length(args) >= 1) args[1] else "results/osmo_covariates"
FIBER <- if (length(args) >= 2) args[2] else "data/fiber_intake_country.csv"
OUT   <- "results/osmo_fiber"
FIG   <- file.path(OUT, "figures")
dir.create(FIG, recursive = TRUE, showWarnings = FALSE)
MIN_COUNTRY_N <- 50  # same minimum as the maps and the sodium analysis

d    <- read_tsv(file.path(DIR, "samples.tsv"), show_col_types = FALSE)
sets <- read_tsv(file.path(DIR, "nacl_gene_sets.tsv"), show_col_types = FALSE)
outcomes <- unique(read_tsv(file.path(DIR, "spearman.tsv"), show_col_types = FALSE)$outcome)

# ---- country fiber (and sodium, for the overlap) -----------------------------------
fiber <- read_csv(FIBER, show_col_types = FALSE) %>%
  transmute(country = country_code, fiber = fiber_g_d, fiber_lo = lower, fiber_hi = upper)
stopifnot(!anyDuplicated(fiber$country))
miss <- setdiff(unique(d$country), fiber$country)
if (length(miss)) stop("no fiber value for: ", paste(miss, collapse = ", "))
sodium <- read_csv("data/sodium_intake_country.csv", show_col_types = FALSE) %>%
  transmute(country = country_code, sodium = sodium_mg_d)
FIBER_SRC <- "Fiber: Global Dietary Database 2018, adults 20-74, g per 2000 kcal/day (GDD energy-standardised)."

# ---- adjusted outcomes (one model per outcome, all samples; as osmo_sodium.R) -------
logt <- function(x) log10(x + min(x[x > 0]) / 2)
y_of <- function(o) if (o == "nacl_ratio") d[[o]] else logt(d[[o]])
z <- function(x) as.numeric(scale(x))
cov_df <- d %>% transmute(age_z = z(age), BMI_z = z(BMI), male, read_length_z = z(read_length),
                          log10_reads_z = z(log10_reads))
if (sd(d$log10_reads) == 0) cov_df$log10_reads_z <- NULL
long <- map_dfr(outcomes, function(o) {
  y <- y_of(o)
  tibble(sample_id = d$sample_id, outcome = o, y = y, res = resid(lm(z(y) ~ ., data = cov_df)))
}) %>% left_join(d %>% select(sample_id, country, income), by = "sample_id")

country_vals <- long %>%
  group_by(country, income, outcome) %>%
  summarise(n = n(), median = median(y), adjusted = mean(res), .groups = "drop") %>%
  left_join(fiber, by = "country") %>%
  left_join(sodium, by = "country")
write_tsv(country_vals, file.path(OUT, "fiber_country.tsv"))
country_main <- filter(country_vals, n >= MIN_COUNTRY_N)
SMALL <- sort(unique(country_vals$country[country_vals$n < MIN_COUNTRY_N]))
SMALL_TXT <- if (length(SMALL)) sprintf("Countries with < %d samples left out: %s.", MIN_COUNTRY_N, paste(SMALL, collapse = ", ")) else ""

# ---- Spearman ---------------------------------------------------------------------
subsets <- list(
  "Countries with n >= 50" = list(country_main, function(x) TRUE),
  "High income only"       = list(country_main, function(x) x$income == "High"),
  "All countries, any n"   = list(country_vals, function(x) TRUE))
sp <- expand_grid(outcome = outcomes, subset = names(subsets), value = c("median", "adjusted")) %>%
  mutate(res = pmap(list(outcome, subset, value), function(o, s, v) {
    def <- subsets[[s]]
    x <- def[[1]] %>% filter(outcome == o)
    x <- x[def[[2]](x), ]
    t <- suppressWarnings(cor.test(x[[v]], x$fiber, method = "spearman"))
    tibble(rho = unname(t$estimate), p = t$p.value, n_units = nrow(x))
  })) %>% unnest(res) %>%
  group_by(subset, value) %>% mutate(q = p.adjust(p, "BH")) %>% ungroup()
write_tsv(sp, file.path(OUT, "fiber_spearman.tsv"))

# fiber vs sodium over the same countries
ctry <- country_vals %>% distinct(country, income, n, fiber, fiber_lo, fiber_hi, sodium)
fs <- map_dfr(names(subsets)[1:3], function(s) {
  x <- ctry[ctry$country %in% subsets[[s]][[1]]$country, ]
  x <- x[subsets[[s]][[2]](x), ]
  t <- suppressWarnings(cor.test(x$fiber, x$sodium, method = "spearman"))
  tibble(subset = s, rho = unname(t$estimate), p = t$p.value, n_units = nrow(x))
})

# ---- figures -----------------------------------------------------------------------
src <- readLines("scripts/03_analysis/osmo_covariates_plots.R")
i <- grep("^theme_Publication <- function", src); j <- i + which(src[(i + 1):length(src)] == "}")[1]
eval(parse(text = src[i:j]))
theme_set(theme_Publication())
INC <- c("High", "Upper-middle", "Lower-middle", "Low")
INC_COL <- c(High = "#fcd39f", `Upper-middle` = "#f4a259", `Lower-middle` = "#d9480f", Low = "#7a1f05")
save <- function(p, name, w, h) ggsave(file.path(FIG, paste0(name, ".pdf")), p, width = w, height = h, bg = "white")
set_lab <- c(nacl_up = "Osmotolerant set", nacl_down = "Osmosensitive set", nacl_ratio = "log2 osmotolerant / osmosensitive")
rho_text <- function(subs) {
  sp %>% filter(outcome %in% names(set_lab), value == "adjusted", subset %in% subs) %>%
    mutate(subset = factor(subset, subs),
           shown = recode(as.character(subset), `Countries with n >= 50` = "",
                          `High income only` = "High income: ")) %>%
    arrange(subset) %>%
    group_by(outcome) %>%
    summarise(label = paste(sprintf("  %srho = %+.2f, p = %.2g (n = %d)", shown, rho, p, n_units),
                            collapse = "\n"), .groups = "drop") %>%
    mutate(outcome = factor(set_lab[outcome], set_lab))
}
RHO_SUBS <- c("Countries with n >= 50", "High income only")

cv <- country_main %>% filter(outcome %in% names(set_lab)) %>%
  mutate(outcome = factor(set_lab[outcome], set_lab), income = factor(income, INC))
country_layers <- function(label_size) list(
  geom_hline(yintercept = 0, colour = "grey70"),
  geom_errorbar(aes(xmin = fiber_lo, xmax = fiber_hi), width = 0, colour = "grey70", orientation = "y"),
  geom_point(aes(size = n, fill = income), shape = 21, colour = "black", stroke = 0.4),
  geom_text_repel(aes(label = country), size = label_size, min.segment.length = 0.2, segment.colour = "grey60",
                  max.overlaps = Inf, seed = 1),
  scale_fill_manual(values = INC_COL, name = NULL, drop = FALSE),
  scale_size_area(max_size = 7, name = "Samples"),
  guides(fill = guide_legend(override.aes = list(size = 4), order = 1), size = guide_legend(order = 2)))

p <- ggplot(cv, aes(fiber, adjusted)) +
  country_layers(2.8) +
  geom_text(data = rho_text(RHO_SUBS), aes(label = label), x = -Inf, y = Inf,
            hjust = 0, vjust = 1.25, size = 3.2, lineheight = 0.95, inherit.aes = FALSE) +
  scale_y_continuous(expand = expansion(mult = c(0.06, 0.32))) +
  facet_wrap(~ outcome, scales = "free_y") +
  labs(x = "Dietary fiber (g per 2000 kcal/day, 95% UI)", y = "Country mean (SD, adjusted)",
       title = "NaCl-model gene sets vs country fiber intake",
       caption = paste("One point per country.", FIBER_SRC,
                       "\nAdjusted for age, BMI, sex, read length and depth (not income). Spearman across countries.", SMALL_TXT))
save(p, "fiber_sets", 13, 5.5)

p <- ggplot(filter(cv, outcome == set_lab[["nacl_ratio"]]), aes(fiber, adjusted)) +
  country_layers(3) +
  geom_text(data = filter(rho_text(RHO_SUBS), outcome == set_lab[["nacl_ratio"]]),
            aes(label = label), x = -Inf, y = Inf, hjust = 0, vjust = 1.25, size = 3.5,
            lineheight = 0.95, inherit.aes = FALSE) +
  scale_y_continuous(expand = expansion(mult = c(0.06, 0.2))) +
  labs(x = "Dietary fiber (g per 2000 kcal/day)",
       y = "log2 ratio osmotolerant / osmosensitive genes\n(country mean, SD, adjusted)",
       caption = paste("One point per country; horizontal bars: 95% UI of fiber intake.",
                       paste0("\n", FIBER_SRC),
                       "\nAdjusted for age, BMI, sex, read length and depth.", paste0("\n", SMALL_TXT))) +
  theme(legend.box = "vertical", plot.caption = element_text(size = 8, colour = "grey30"))
save(p, "fiber_ratio", 6.5, 6)

# fiber vs sodium
fs_main <- fs %>% filter(subset == "Countries with n >= 50")
p <- ggplot(filter(ctry, n >= MIN_COUNTRY_N) %>% mutate(income = factor(income, INC)), aes(fiber, sodium)) +
  geom_errorbar(aes(xmin = fiber_lo, xmax = fiber_hi), width = 0, colour = "grey70", orientation = "y") +
  geom_point(aes(size = n, fill = income), shape = 21, colour = "black", stroke = 0.4) +
  geom_text_repel(aes(label = country), size = 3, min.segment.length = 0.2, segment.colour = "grey60",
                  max.overlaps = Inf, seed = 1) +
  scale_fill_manual(values = INC_COL, name = NULL, drop = FALSE) +
  scale_size_area(max_size = 7, name = "Samples") +
  labs(x = "Dietary fiber (g per 2000 kcal/day)", y = "Sodium intake (mg/day)",
       title = sprintf("rho = %+.2f, p = %.2g (n = %d)", fs_main$rho, fs_main$p, fs_main$n_units),
       caption = paste(FIBER_SRC, "Sodium as in the sodium analysis.", SMALL_TXT)) +
  guides(fill = guide_legend(override.aes = list(size = 4), order = 1), size = guide_legend(order = 2)) +
  theme(legend.box = "vertical", plot.title = element_text(size = 11, face = "plain"),
        plot.caption = element_text(size = 8, colour = "grey30"))
save(p, "fiber_sodium", 6.5, 6)

# rho heatmap over genes and subsets (adjusted values)
grp <- function(u) {
  s <- sets %>% filter(unit == u)
  if (!nrow(s) || u %in% c("osmo_sum", "nacl_up", "nacl_down", "nacl_ratio", "nacl_up_all", "nacl_down_all"))
    return("Sums")
  ifelse(s$direction == "osmotolerant", "Osmotolerant", "Osmosensitive")
}
pretty <- c(osmo_sum = "All genes", nacl_up = "Osmotolerant set", nacl_down = "Osmosensitive set",
            nacl_ratio = "log2 osmotolerant / osmosensitive", nacl_up_all = "Osmotolerant, all genes",
            nacl_down_all = "Osmosensitive, all genes")
hm <- sp %>% filter(value == "adjusted") %>%
  mutate(group = factor(map_chr(outcome, grp), c("Sums", "Osmotolerant", "Osmosensitive")),
         rank = match(outcome, c(names(pretty), sets$unit)),
         outcome = reorder(outcome, -rank),
         subset_lab = paste0(subset, "\n(", n_units, ")"),
         subset_lab = factor(subset_lab, unique(subset_lab[order(match(subset, names(subsets)))])),
         label = ifelse(q < 0.05, sprintf("%+.2f", rho), ""))
p <- ggplot(hm, aes(subset_lab, outcome, fill = rho)) +
  geom_tile(colour = "white", linewidth = 0.6) +
  geom_text(aes(label = label), size = 3) +
  scale_fill_gradient2(low = "#257de0", mid = "#efefef", high = "#ec4647", limits = c(-1, 1), name = "rho") +
  guides(fill = guide_colourbar(barwidth = unit(6, "cm"), title.vjust = 0.8)) +
  scale_y_discrete(labels = function(x) ifelse(x %in% names(pretty), pretty[x], x)) +
  facet_grid(group ~ ., scales = "free", space = "free", switch = "y") +
  labs(x = NULL, y = NULL, title = "Fiber intake vs adjusted country means",
       caption = paste("Spearman across countries (number in brackets).",
                       "Values shown where FDR q < 0.05 within a subset.",
                       paste0("\n", FIBER_SRC),
                       sprintf("Subsets: >= %d samples, except 'All countries, any n'.", MIN_COUNTRY_N),
                       "\nGenes ordered by NaCl-model importance.")) +
  theme(panel.grid = element_blank(), panel.grid.major = element_blank(),
        strip.placement = "outside", strip.text.y.left = element_text(angle = 0, size = 8.5),
        axis.text.x = element_text(angle = 30, hjust = 1, size = 10))
save(p, "fiber_heatmap", 7.5, 8.5)

cat("countries:", n_distinct(country_vals$country), " with n >=", MIN_COUNTRY_N, ":",
    n_distinct(country_main$country), "\n")
print(as.data.frame(ctry %>% arrange(desc(n))), row.names = FALSE)
cat("\nfiber vs sodium (Spearman):\n")
print(as.data.frame(fs %>% mutate(across(where(is.numeric), ~ signif(.x, 2)))), row.names = FALSE)
cat("\n")
print(sp %>% filter(outcome %in% names(set_lab), value != "median") %>%
        select(outcome, subset, value, rho, p) %>%
        pivot_wider(names_from = value, values_from = c(rho, p)) %>%
        mutate(across(where(is.numeric), ~ signif(.x, 2))) %>%
        arrange(outcome, match(subset, names(subsets))), n = 50)
