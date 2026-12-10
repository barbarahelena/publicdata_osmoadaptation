#!/usr/bin/env Rscript
# Figures for the osmogene covariate scan. Reads the tables osmo_covariates.R wrote.
#
# Output: <dir>/figures/*.pdf
#   heatmap_spearman      unadjusted rho, gene x covariate
#   heatmap_adjusted      standardised beta from the joint linear model
#   forest_income         adjusted income-group effects (vs high), with leave-one-study-out fits
#   box_income            log10 RPM per gene by income group
#   nacl_sets_income      osmotolerant sum, osmosensitive sum and their ratio by income group
#   nacl_up_vs_down       osmotolerant against osmosensitive sum per sample
#   scatter_age_bmi       the NaCl sums vs age and BMI, by sex
#   box_sex               the NaCl sums by sex
#   study_medians         per-study median ratio, by income group
#   read_length           trkA and gor vs read length (the technical covariate)
#   map_nacl_ratio, map_nacl_down, map_nacl_up   country medians on a world map
#
#   Rscript scripts/03_analysis/osmo_covariates_plots.R [results/osmo_covariates]

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(ggplot2)
  library(maps)
})

theme_Publication <- function(base_size=14, base_family="sans") {
    library(grid)
    library(ggthemes)
    (theme_foundation(base_size=base_size, base_family=base_family)
        + theme(plot.title = element_text(face = "bold",
                                          size = rel(1.0), hjust = 0.5),
                text = element_text(family = "Helvetica"),
                panel.background = element_rect(colour = NA, fill = NA),
                plot.background = element_rect(colour = NA, fill = NA),
                panel.border = element_rect(colour = NA),
                axis.title = element_text(face = "bold",size = rel(0.9)),
                axis.title.y = element_text(angle=90, vjust =2),
                axis.title.x = element_text(vjust = -0.2),
                axis.text = element_text(size = rel(0.9)),
                axis.text.x = element_text(angle = 0),
                axis.line = element_line(colour="black"),
                axis.ticks = element_line(),
                panel.grid.major = element_line(colour="#f0f0f0"),
                panel.grid.minor = element_blank(),
                legend.key = element_rect(colour = NA),
                legend.position = "bottom",
                legend.key.size= unit(0.7, "cm"),
                legend.spacing  = unit(0, "cm"),
                plot.margin=unit(c(10,5,5,5),"mm"),
                strip.background=element_rect(colour="#f0f0f0",fill="#f0f0f0"),
                strip.text = element_text(face="bold"),
                plot.caption = element_text(size = rel(0.7), face = "italic")
        ))
}

DIR <- if (length(commandArgs(TRUE))) commandArgs(TRUE)[1] else "results/osmo_covariates"
FIG <- file.path(DIR, "figures")
dir.create(FIG, showWarnings = FALSE, recursive = TRUE)

sp   <- read_tsv(file.path(DIR, "spearman.tsv"), show_col_types = FALSE)
adj  <- read_tsv(file.path(DIR, "lm_adjusted.tsv"), show_col_types = FALSE)
loso <- read_tsv(file.path(DIR, "income_loso.tsv"), show_col_types = FALSE)
ct   <- read_tsv(file.path(DIR, "country_medians.tsv"), show_col_types = FALSE)
st   <- read_tsv(file.path(DIR, "study_medians.tsv"), show_col_types = FALSE)
d    <- read_tsv(file.path(DIR, "samples.tsv"), show_col_types = FALSE)

# genes grouped by their direction in the NaCl model (nacl_gene_sets.tsv), in model rank order;
# the rare genes (presence/absence only) are not in these figures
sets <- read_tsv(file.path(DIR, "nacl_gene_sets.tsv"), show_col_types = FALSE)
modelled <- unique(sp$outcome)
SUMS <- c("osmo_sum", "nacl_up", "nacl_down", "nacl_ratio", "nacl_up_all", "nacl_down_all")
# genes in model-importance order within each direction block
pick <- function(dir) sets %>% filter(direction == dir, unit %in% modelled) %>% arrange(rank) %>% pull(unit)
in_set <- function(s) sets %>% filter(main_set == s, unit %in% modelled) %>% arrange(rank) %>% pull(unit)
groups <- list(
  "Sums"        = SUMS,
  "Osmotolerant" = pick("osmotolerant"),
  "Osmosensitive" = pick("osmosensitive"))
ORDER_TXT <- sprintf(paste("Genes ordered by NaCl-model importance; the osmotolerant and osmosensitive sets are\n",
                           "the top-15 features (%s; %s)."),
                     paste(in_set("nacl_up"), collapse = ", "), paste(in_set("nacl_down"), collapse = ", "))
gene_group <- tibble(outcome = unlist(groups),
                     group = factor(rep(names(groups), lengths(groups)), names(groups)))
pretty_outcome <- c(osmo_sum = "All genes", nacl_up = "Osmotolerant set", nacl_down = "Osmosensitive set",
                    nacl_ratio = "log2 osmotolerant / osmosensitive", nacl_up_all = "Osmotolerant, all genes",
                    nacl_down_all = "Osmosensitive, all genes")
lab_outcome <- function(x) ifelse(x %in% names(pretty_outcome), pretty_outcome[x], x)
order_outcomes <- function(df) {
  df %>% inner_join(gene_group, by = "outcome") %>%
    mutate(outcome = factor(outcome, rev(gene_group$outcome)))
}
INC <- c("High", "Upper-middle", "Lower-middle", "Low")
INC_COL <- c(High = "#fcd39f", `Upper-middle` = "#f4a259", `Lower-middle` = "#d9480f", Low = "#7a1f05")
contrast_levels <- paste(INC[-1], "vs high")
covar_levels <- c("Age", "BMI", "Male sex", "Lower income (rank)", contrast_levels, "Shannon",
                  "Read length", "Sequencing depth")
n_shannon <- sum(!is.na(d$shannon))
all_shannon <- n_shannon == nrow(d)
SHANNON_TXT <- if (all_shannon) "Shannon: MetaPhlAn SGB level." else
  sprintf("Shannon: %d of %d samples (with a MetaPhlAn profile).", n_shannon, nrow(d))
SHANNON_ADJ_TXT <- if (all_shannon) "Shannon: same model + Shannon (its own beta only; other columns from the model without it)." else
  sprintf("Shannon: same model + Shannon, fitted on the %d of %d samples with a MetaPhlAn profile; other columns: all samples.",
          n_shannon, nrow(d))
d <- d %>% mutate(income = factor(income, INC))
n_inc <- table(d$income)
inc_axis <- setNames(sprintf("%s\n(n=%d)", INC, n_inc[INC]), INC)
MODEL_TXT <- "Model: age + BMI + sex + income group + read length + depth"

theme_set(theme_Publication())

save <- function(p, name, w, h) {
  ggsave(file.path(FIG, paste0(name, ".pdf")), p, width = w, height = h, bg = "white")
}

# ---- heatmaps ---------------------------------------------------------------
heatmap <- function(df, title, fill_lab, lim, caption) {
  df %>% order_outcomes() %>%
    mutate(covariate_label = factor(covariate_label, covar_levels),
           v = pmax(pmin(v, lim), -lim),
           label = ifelse(q < 0.05, sprintf("%+.2f", raw), "")) %>%
    ggplot(aes(covariate_label, outcome, fill = v)) +
    geom_tile(colour = "white", linewidth = 0.6) +
    geom_text(aes(label = label), size = 3) +
    scale_fill_gradient2(low = "#257de0", mid = "#efefef", high = "#ec4647",
                         limits = c(-lim, lim), name = fill_lab) +
    guides(fill = guide_colourbar(barwidth = unit(6, "cm"), title.vjust = 0.8)) +
    scale_y_discrete(labels = lab_outcome) +
    facet_grid(group ~ ., scales = "free_y", space = "free_y", switch = "y") +
    labs(x = NULL, y = NULL, title = title, caption = caption) +
    theme(panel.grid = element_blank(), panel.grid.major = element_blank(),
          strip.placement = "outside", strip.text.y.left = element_text(angle = 0, size = 8.5),
          axis.text.x = element_text(angle = 30, hjust = 1))
}
p <- heatmap(sp %>% mutate(v = rho, raw = rho), "Unadjusted Spearman correlations", "rho", 0.6,
             paste("Values shown where FDR q < 0.05 (Benjamini-Hochberg over the whole grid). Male sex coded 0/1.\n",
                   SHANNON_TXT, "\n", ORDER_TXT))
save(p, "heatmap_spearman", 9, 8)

p <- heatmap(adj %>% mutate(v = beta, raw = beta), "Adjusted associations (one linear model per outcome)",
             "beta (SD)", 1.5,
             paste0("Outcome: standardised log10 RPM. ", MODEL_TXT, "; income groups vs high income.",
                    "\n", SHANNON_ADJ_TXT,
                    "\nValues shown where FDR q < 0.05. Colour capped at |beta| = 1.5.\n", ORDER_TXT))
save(p, "heatmap_adjusted", 9.5, 8)

# ---- forest: income groups vs high -----------------------------------------
fr <- adj %>% filter(covariate_label %in% contrast_levels) %>%
  select(outcome, covariate_label, beta, lo, hi, q) %>% order_outcomes() %>%
  mutate(covariate_label = factor(covariate_label, contrast_levels))
lo_pts <- loso %>% filter(dropped != "none") %>% order_outcomes() %>%
  mutate(covariate_label = factor(covariate_label, contrast_levels))
studies_in <- function(lv) paste(sort(unique(d$country[d$income == lv])), collapse = ", ")
p <- ggplot(fr, aes(beta, outcome)) +
  geom_vline(xintercept = 0, colour = "grey40") +
  geom_point(data = lo_pts, shape = 1, size = 1.8, colour = "grey55") +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = 0, linewidth = 0.7, orientation = "y") +
  geom_point(aes(fill = q < 0.05), shape = 21, size = 2.6, stroke = 0.8) +
  scale_fill_manual(values = c(`TRUE` = "black", `FALSE` = "white"), labels = c("q >= 0.05", "q < 0.05"),
                    name = "All studies") +
  scale_y_discrete(labels = lab_outcome) +
  facet_grid(group ~ covariate_label, scales = "free_y", space = "free_y", switch = "y") +
  labs(x = "Difference from high income (SD, adjusted)", y = NULL,
       title = "Income-group effect per gene",
       caption = paste0(MODEL_TXT, "; 95% CI. Grey circles: refits leaving out one non-high-income study.\n",
                        sprintf("Upper-middle: %s (%d). Lower-middle: %s (%d). Low: %s (%d). High: %d samples.",
                                studies_in("Upper-middle"), n_inc[["Upper-middle"]],
                                studies_in("Lower-middle"), n_inc[["Lower-middle"]],
                                studies_in("Low"), n_inc[["Low"]], n_inc[["High"]]))) +
  theme(strip.placement = "outside", strip.text.y.left = element_text(angle = 0, size = 8.5),
        panel.grid.major.y = element_blank())
save(p, "forest_income", 12, 7.5)

# ---- boxplots per gene by income -------------------------------------------
genes <- setdiff(gene_group$outcome, SUMS)
long <- d %>%
  select(sample_id, income, all_of(genes)) %>%
  pivot_longer(all_of(genes), names_to = "gene", values_to = "rpm") %>%
  group_by(gene) %>% mutate(log_rpm = log10(rpm + min(rpm[rpm > 0]) / 2)) %>% ungroup() %>%
  mutate(gene = factor(gene, genes))
set.seed(1)
p <- ggplot(long, aes(income, log_rpm)) +
  geom_boxplot(outlier.shape = NA, width = 0.6, colour = "grey30") +
  geom_jitter(aes(colour = income), width = 0.18, size = 0.5, alpha = 0.5) +
  scale_colour_manual(values = INC_COL, name = "Income group") +
  facet_wrap(~ gene, scales = "free_y", ncol = 6) +
  labs(x = NULL, y = "log10 RPM", title = "Gene abundance by country income group",
       caption = "Unadjusted. Pseudocount: half the smallest non-zero value per gene.") +
  guides(colour = guide_legend(override.aes = list(size = 2.5, alpha = 1))) +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
save(p, "box_income", 12, 8.5)

# ---- the NaCl sets by income ------------------------------------------------
set_lab <- c(nacl_up = "Osmotolerant set, log10 RPM", nacl_down = "Osmosensitive set, log10 RPM",
             nacl_ratio = "log2 osmotolerant / osmosensitive")
pops <- d %>%
  mutate(nacl_up = log10(nacl_up), nacl_down = log10(nacl_down)) %>%
  pivot_longer(c(nacl_up, nacl_down, nacl_ratio), names_to = "set", values_to = "y") %>%
  mutate(set = factor(set_lab[set], set_lab))
beta_lab <- adj %>% filter(covariate_label %in% contrast_levels, outcome %in% names(set_lab)) %>%
  transmute(set = factor(set_lab[outcome], set_lab),
            income = factor(sub(" vs high", "", covariate_label), INC),
            label = paste0(sprintf("%+.2f", beta), ifelse(q < 0.05, "*", "")))
set.seed(1)
p <- ggplot(pops, aes(income, y)) +
  geom_boxplot(outlier.shape = NA, width = 0.55, colour = "grey30") +
  geom_jitter(aes(colour = income), width = 0.18, size = 0.8, alpha = 0.6) +
  geom_text(data = beta_lab, aes(label = label), y = Inf, vjust = 1.4, size = 3.2) +
  scale_colour_manual(values = INC_COL, guide = "none") +
  scale_x_discrete(labels = inc_axis) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) +
  facet_wrap(~ set, scales = "free_y") +
  labs(x = NULL, y = NULL, title = "NaCl-model gene sets by country income group",
       caption = paste("Numbers: adjusted difference from high income (SD), * FDR q < 0.05.", MODEL_TXT, "\n",
                       "Osmotolerant set:", paste(in_set("nacl_up"), collapse = ", "), "(+ rare ectA, mrpB, ectC).",
                       "Osmosensitive set:", paste(in_set("nacl_down"), collapse = ", "))) +
  theme(axis.text.x = element_text(size = 9))
save(p, "nacl_sets_income", 12, 5)

p <- ggplot(d %>% arrange(income), aes(log10(nacl_down), log10(nacl_up))) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey60") +
  geom_point(aes(colour = income), size = 1.2, alpha = 0.75) +
  scale_colour_manual(values = INC_COL, name = NULL) +
  coord_equal() +
  labs(x = "Osmosensitive set (log10 RPM)", y = "Osmotolerant set (log10 RPM)",
       title = "Osmotolerant against osmosensitive genes per sample", caption = "Dashed line: equal RPM.") +
  guides(colour = guide_legend(nrow = 2, override.aes = list(size = 2.5, alpha = 1)))
save(p, "nacl_up_vs_down", 6, 6.5)

# ---- NaCl sets vs age and BMI -----------------------------------------------
sc <- d %>%
  transmute(sample_id, gender, age, BMI,
            nacl_up = log10(nacl_up), nacl_down = log10(nacl_down), nacl_ratio) %>%
  pivot_longer(c(nacl_up, nacl_down, nacl_ratio), names_to = "outcome_id", values_to = "y") %>%
  pivot_longer(c(age, BMI), names_to = "covariate", values_to = "x") %>%
  mutate(covariate = recode(covariate, age = "Age (years)", BMI = "BMI (kg/m2)"),
         outcome = factor(set_lab[outcome_id], set_lab))
rho_lab <- sp %>% filter(outcome %in% names(set_lab), covariate %in% c("age", "BMI")) %>%
  transmute(outcome = factor(set_lab[outcome], set_lab),
            covariate = recode(covariate, age = "Age (years)", BMI = "BMI (kg/m2)"),
            label = sprintf("rho = %+.2f, q = %.2g", rho, q))
p <- ggplot(sc, aes(x, y)) +
  geom_point(aes(colour = gender), size = 0.9, alpha = 0.5) +
  geom_smooth(method = "loess", formula = y ~ x, colour = "black", linewidth = 0.8, se = TRUE) +
  geom_text(data = rho_lab, aes(label = label), x = -Inf, y = Inf, hjust = -0.05, vjust = 1.4,
            size = 3.2, inherit.aes = FALSE) +
  scale_colour_manual(values = c(female = "#257de0", male = "#ec4647"), name = NULL) +
  facet_grid(outcome ~ covariate, scales = "free") +
  labs(x = NULL, y = NULL, title = "NaCl-model gene sets vs age and BMI",
       caption = "Unadjusted Spearman rho; loess fit with 95% band.") +
  guides(colour = guide_legend(override.aes = list(size = 2.5, alpha = 1)))
save(p, "scatter_age_bmi", 8, 9)

# ---- by sex -----------------------------------------------------------------
sx <- sc %>% distinct(sample_id, gender, outcome, y)
p <- ggplot(sx, aes(gender, y)) +
  geom_boxplot(outlier.shape = NA, width = 0.5) +
  geom_jitter(width = 0.15, size = 0.7, alpha = 0.4, colour = "grey55") +
  facet_wrap(~ outcome, scales = "free_y") +
  labs(x = NULL, y = NULL, title = "NaCl-model gene sets by sex",
       caption = sprintf("Unadjusted: %d women, %d men.", sum(d$gender == "female"), sum(d$gender == "male")))
save(p, "box_sex", 8.5, 4.2)

# ---- per-study medians ------------------------------------------------------
sm <- st %>%
  mutate(lab = paste0(study_name, " (", country, ", n=", n, ")"),
         lab = reorder(lab, nacl_ratio),
         income = factor(income, INC))
p <- ggplot(sm, aes(nacl_ratio, lab, fill = income)) +
  geom_point(aes(size = n), shape = 21, colour = "grey30", stroke = 0.3) +
  scale_fill_manual(values = INC_COL, name = NULL) +
  scale_size_area(max_size = 5, name = "Samples") +
  labs(x = "Median log2 (osmotolerant / osmosensitive RPM)", y = NULL, title = "Study medians") +
  guides(fill = guide_legend(nrow = 2, override.aes = list(size = 3))) +
  theme(legend.box = "vertical")
save(p, "study_medians", 7.5, 6.5)

# ---- read length ------------------------------------------------------------
rl <- d %>% select(read_length, income, trkA, gor) %>%
  pivot_longer(c(trkA, gor), names_to = "gene", values_to = "rpm")
p <- ggplot(rl, aes(factor(read_length), log10(rpm + 0.05))) +
  geom_boxplot(outlier.shape = NA, colour = "grey30") +
  geom_jitter(aes(colour = income), width = 0.2, size = 0.6, alpha = 0.6) +
  scale_colour_manual(values = INC_COL, name = NULL) +
  facet_wrap(~ gene, scales = "free_y", ncol = 1) +
  labs(x = "Median read length (bp)", y = "log10 RPM", title = "Read length as a technical covariate") +
  guides(colour = guide_legend(override.aes = list(size = 2.5, alpha = 1))) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
save(p, "read_length", 9, 6)

# ---- maps: country medians --------------------------------------------------
# ISO3 -> region name in maps::map_data("world")
MAP_NAME <- c(AUT = "Austria", CAN = "Canada", CHN = "China", CMR = "Cameroon", DEU = "Germany",
              DNK = "Denmark", ESP = "Spain", EST = "Estonia", FIN = "Finland", FRA = "France",
              GBR = "UK", HUN = "Hungary", IND = "India", IRL = "Ireland", ISL = "Iceland",
              ISR = "Israel", ITA = "Italy", LUX = "Luxembourg", MDG = "Madagascar",
              NLD = "Netherlands", NOR = "Norway", SVK = "Slovakia", SWE = "Sweden", USA = "USA")
unknown <- setdiff(ct$country, names(MAP_NAME))
if (length(unknown)) stop("add to MAP_NAME: ", paste(unknown, collapse = ", "))
world <- map_data("world") %>% filter(region != "Antarctica")
# countries with fewer than MIN_COUNTRY_N samples are left grey, without a point: a median of
# a handful of samples from one study says little about a country
MIN_COUNTRY_N <- 50
ctm <- ct %>% filter(n >= MIN_COUNTRY_N) %>% mutate(region = MAP_NAME[country])
# label position: mean of each country's largest polygon (avoids Alaska, islands)
centre <- world %>% filter(region %in% ctm$region) %>%
  group_by(region, group) %>% mutate(np = n()) %>% group_by(region) %>%
  filter(np == max(np)) %>% summarise(long = mean(long), lat = mean(lat), .groups = "drop")
ctm <- left_join(ctm, centre, by = "region")

map_plot <- function(var, fill_lab, title, fn) {
  dat <- ctm %>% mutate(v = fn(.data[[var]]))
  w <- left_join(world, dat %>% select(region, v), by = "region")
  base <- function(xlim, ylim, pt_max, show_legend) {
    ggplot() +
      geom_polygon(data = w, aes(long, lat, group = group, fill = v), colour = "white", linewidth = 0.15) +
      geom_point(data = dat, aes(long, lat, size = n), shape = 21, fill = "white", colour = "black",
                 stroke = 0.4, alpha = 0.85) +
      scale_fill_viridis_c(option = "mako", direction = -1, na.value = "grey88", name = fill_lab,
                           limits = range(dat$v)) +
      scale_size_area(max_size = pt_max, name = "Samples", limits = c(0, max(dat$n))) +
      coord_quickmap(xlim = xlim, ylim = ylim, expand = FALSE) +
      theme(axis.line = element_blank(), axis.text = element_blank(), axis.text.x = element_blank(),
            axis.ticks = element_blank(), axis.title = element_blank(), axis.title.x = element_blank(),
            axis.title.y = element_blank(), panel.grid.major = element_blank(),
            legend.position = if (show_legend) "bottom" else "none",
            panel.background = element_rect(fill = "white", colour = NA))
  }
  eu <- base(c(-12, 22), c(35, 66), 5, FALSE) +
    theme(panel.border = element_rect(colour = "grey40", fill = NA, linewidth = 0.4),
          plot.margin = margin(0, 0, 0, 0))
  base(c(-170, 180), c(-58, 84), 5, TRUE) +
    annotate("rect", xmin = -12, xmax = 22, ymin = 35, ymax = 66, fill = NA, colour = "grey40", linewidth = 0.3) +
    annotation_custom(ggplotGrob(eu), xmin = -170, xmax = -75, ymin = -58, ymax = 12) +
    guides(fill = guide_colourbar(barwidth = unit(6, "cm"), title.position = "top"),
           size = guide_legend(title.position = "top")) +
    labs(title = title,
         caption = paste("Median per country over all its samples (mixing studies and read lengths); unadjusted.",
                         sprintf("\nGrey: fewer than %d samples (not shown: %s). Inset: Europe.", MIN_COUNTRY_N,
                                 paste(sort(ct$country[ct$n < MIN_COUNTRY_N]), collapse = ", ")))) +
    theme(plot.margin = margin(10, 10, 10, 10))
}
# build each map before save(): ggplotGrob() inside an open ggsave() device starts a
# new page, which leaves page 1 of the PDF blank
maps_to_draw <- list(
  map_nacl_ratio = list("nacl_ratio", "Median log2 osmotolerant / osmosensitive", "NaCl-model gene ratio by country", identity),
  map_nacl_down  = list("nacl_down", "Median log10 RPM", "Osmosensitive set (kdpA, nhaA) by country", log10),
  map_nacl_up    = list("nacl_up", "Median log10 RPM", "Osmotolerant set by country", log10))
for (nm in names(maps_to_draw)) {
  p <- do.call(map_plot, maps_to_draw[[nm]])
  save(p, nm, 11, 6.5)
}

cat("figures written to", FIG, "\n")
