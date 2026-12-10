#!/usr/bin/env Rscript
# Figures for the alpha-diversity analysis. Reads the tables osmo_diversity.R wrote and the
# gene sets from osmo_covariates.R.
#
# Output: <dir>/figures/*.pdf
#   diversity_income        Shannon and SGB richness by income group
#   nacl_vs_diversity       osmotolerant, osmosensitive and their ratio against Shannon and richness
#   forest_diversity        adjusted association of each gene / sum with Shannon and richness
#   forest_income_diversity income-group effects without and with adjustment for diversity
#
#   Rscript scripts/03_analysis/osmo_diversity_plots.R [results/osmo_diversity] [results/osmo_covariates]

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(ggplot2)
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

args <- commandArgs(TRUE)
DIR <- if (length(args) >= 1) args[1] else "results/osmo_diversity"
COV <- if (length(args) >= 2) args[2] else "results/osmo_covariates"
FIG <- file.path(DIR, "figures")
dir.create(FIG, showWarnings = FALSE, recursive = TRUE)

d    <- read_tsv(file.path(DIR, "samples.tsv"), show_col_types = FALSE, guess_max = 1e5)
dcov <- read_tsv(file.path(DIR, "diversity_covariates.tsv"), show_col_types = FALSE)
sp   <- read_tsv(file.path(DIR, "spearman.tsv"), show_col_types = FALSE)
lmd  <- read_tsv(file.path(DIR, "lm_diversity.tsv"), show_col_types = FALSE)
inc  <- read_tsv(file.path(DIR, "income_diversity.tsv"), show_col_types = FALSE)
sets <- read_tsv(file.path(COV, "nacl_gene_sets.tsv"), show_col_types = FALSE)

theme_set(theme_Publication())
save <- function(p, name, w, h) ggsave(file.path(FIG, paste0(name, ".pdf")), p, width = w, height = h, bg = "white")

INC <- c("High", "Upper-middle", "Lower-middle", "Low")
INC_COL <- c(High = "#fcd39f", `Upper-middle` = "#f4a259", `Lower-middle` = "#d9480f", Low = "#7a1f05")
d <- d %>% mutate(income = factor(income, INC))
n_inc <- table(d$income)
inc_axis <- setNames(sprintf("%s\n(n=%d)", INC, n_inc[INC]), INC)
DIV_LAB <- c(shannon = "Shannon", richness = "Richness (SGBs)")
MODEL_TXT <- "Model: age + BMI + sex + income group + read length + depth"
N_TXT <- sprintf("%d samples with MetaPhlAn profiles (%s).", nrow(d),
                 paste(sort(unique(d$batch)), collapse = ", "))

# outcome grouping and order as in osmo_covariates_plots.R
SUMS <- c("osmo_sum", "nacl_up", "nacl_down", "nacl_ratio", "nacl_up_all", "nacl_down_all")
modelled <- unique(lmd$outcome)
pick <- function(dir) sets %>% filter(direction == dir, unit %in% modelled) %>% arrange(rank) %>% pull(unit)
groups <- list(Sums = SUMS, Osmotolerant = pick("osmotolerant"), Osmosensitive = pick("osmosensitive"))
gene_group <- tibble(outcome = unlist(groups), group = factor(rep(names(groups), lengths(groups)), names(groups)))
pretty_outcome <- c(osmo_sum = "All genes", nacl_up = "Osmotolerant set", nacl_down = "Osmosensitive set",
                    nacl_ratio = "log2 osmotolerant / osmosensitive", nacl_up_all = "Osmotolerant, all genes",
                    nacl_down_all = "Osmosensitive, all genes")
lab_outcome <- function(x) ifelse(x %in% names(pretty_outcome), pretty_outcome[x], x)
order_outcomes <- function(df) df %>% inner_join(gene_group, by = "outcome") %>%
  mutate(outcome = factor(outcome, rev(gene_group$outcome)))
set_names <- function(s) paste(sets$unit[sets$main_set %in% s], collapse = ", ")

# ---- diversity by income ------------------------------------------------------
dv <- d %>% pivot_longer(c(shannon, richness), names_to = "div", values_to = "y") %>%
  mutate(div = factor(DIV_LAB[div], DIV_LAB))
beta_lab <- dcov %>% filter(startsWith(term, "income")) %>%
  transmute(div = factor(DIV_LAB[diversity], DIV_LAB),
            income = factor(sub("^income", "", term), INC),
            label = paste0(sprintf("%+.2f", beta), ifelse(p < 0.05, "*", "")))
set.seed(1)
p <- ggplot(dv, aes(income, y)) +
  geom_boxplot(outlier.shape = NA, width = 0.55, colour = "grey30") +
  geom_jitter(aes(colour = income), width = 0.18, size = 0.8, alpha = 0.6) +
  geom_text(data = beta_lab, aes(label = label), y = Inf, vjust = 1.4, size = 3.2) +
  scale_colour_manual(values = INC_COL, guide = "none") +
  scale_x_discrete(labels = inc_axis) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) +
  facet_wrap(~ div, scales = "free_y") +
  labs(x = NULL, y = NULL, title = "Alpha diversity by country income group",
       caption = paste("Numbers: adjusted difference from high income (SD), * p < 0.05.", MODEL_TXT, "\n",
                       N_TXT, "MetaPhlAn SGB level, unclassified reads excluded.",
                       "Upper-middle is China only.")) +
  theme(axis.text.x = element_text(size = 9))
save(p, "diversity_income", 9, 5)

# ---- NaCl sets against diversity ------------------------------------------------
set_lab <- c(nacl_up = "Osmotolerant set\nlog10 RPM", nacl_down = "Osmosensitive set\nlog10 RPM",
             nacl_ratio = "log2 osmotolerant /\nosmosensitive")
sc <- d %>%
  transmute(sample_id, income, shannon, richness,
            nacl_up = log10(nacl_up), nacl_down = log10(nacl_down), nacl_ratio) %>%
  pivot_longer(names(set_lab), names_to = "outcome", values_to = "y") %>%
  pivot_longer(c(shannon, richness), names_to = "div", values_to = "x") %>%
  mutate(outcome = factor(set_lab[outcome], set_lab), div = factor(DIV_LAB[div], DIV_LAB))
stat_lab <- sp %>% filter(outcome %in% names(set_lab)) %>%
  inner_join(lmd %>% select(outcome, diversity, beta, q_adj = q), by = c("outcome", "diversity")) %>%
  transmute(outcome = factor(set_lab[outcome], set_lab), div = factor(DIV_LAB[diversity], DIV_LAB),
            label = sprintf("rho = %+.2f; adj. beta = %+.2f%s", rho, beta, ifelse(q_adj < 0.05, "*", "")))
p <- ggplot(sc %>% arrange(income), aes(x, y)) +
  geom_point(aes(colour = income), size = 0.9, alpha = 0.6) +
  geom_smooth(method = "loess", formula = y ~ x, colour = "black", linewidth = 0.8, se = TRUE) +
  geom_text(data = stat_lab, aes(label = label), x = -Inf, y = Inf, hjust = -0.04, vjust = 1.4,
            size = 3, inherit.aes = FALSE) +
  scale_colour_manual(values = INC_COL, name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.18))) +
  facet_grid(outcome ~ div, scales = "free") +
  labs(x = NULL, y = NULL, title = "NaCl-model gene sets against alpha diversity",
       caption = paste0("rho: unadjusted Spearman. adj. beta: SD per SD of diversity; * FDR q < 0.05.\n",
                        MODEL_TXT, " + diversity. Loess fit with 95% band.\nOsmotolerant: ",
                        set_names("nacl_up"), ". Osmosensitive: ", set_names("nacl_down"), ".")) +
  guides(colour = guide_legend(nrow = 1, override.aes = list(size = 2.5, alpha = 1)))
save(p, "nacl_vs_diversity", 9, 9.5)

# ---- forest: diversity beta per outcome -------------------------------------------
fd <- lmd %>% order_outcomes() %>% mutate(div = factor(DIV_LAB[diversity], DIV_LAB))
p <- ggplot(fd, aes(beta, outcome)) +
  geom_vline(xintercept = 0, colour = "grey40") +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = 0, linewidth = 0.7, orientation = "y") +
  geom_point(aes(fill = q < 0.05), shape = 21, size = 2.6, stroke = 0.8) +
  scale_fill_manual(values = c(`TRUE` = "black", `FALSE` = "white"), labels = c("q >= 0.05", "q < 0.05"), name = NULL) +
  scale_y_discrete(labels = lab_outcome) +
  facet_grid(group ~ div, scales = "free_y", space = "free_y", switch = "y") +
  labs(x = "SD of gene abundance per SD of diversity (adjusted)", y = NULL,
       title = "Osmoadaptation genes and alpha diversity",
       caption = paste0("Outcome: standardised log10 RPM (ratio: log2); 95% CI.\n", MODEL_TXT,
                        "\n+ Shannon or richness (separate models). ", N_TXT)) +
  theme(strip.placement = "outside", strip.text.y.left = element_text(angle = 0, size = 8.5),
        panel.grid.major.y = element_blank())
save(p, "forest_diversity", 9.5, 7.5)

# ---- forest: income effects with and without diversity ------------------------------
ADJ_LAB <- c(none = "Covariates only", shannon = "+ Shannon", richness = "+ Richness")
ADJ_COL <- c("Covariates only" = "black", "+ Shannon" = "#257de0", "+ Richness" = "#ec4647")
ADJ_SHP <- c("Covariates only" = 16, "+ Shannon" = 17, "+ Richness" = 15)
contrast_levels <- paste(INC[-1], "vs high")
fi <- inc %>% order_outcomes() %>%
  mutate(adjustment = factor(ADJ_LAB[adjustment], ADJ_LAB), contrast = factor(contrast, contrast_levels))
pd <- position_dodge(width = 0.7)
p <- ggplot(fi, aes(beta, outcome, colour = adjustment, shape = adjustment)) +
  geom_vline(xintercept = 0, colour = "grey40") +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = 0, linewidth = 0.5, orientation = "y", position = pd) +
  geom_point(size = 1.9, position = pd) +
  scale_colour_manual(values = ADJ_COL, name = NULL) +
  scale_shape_manual(values = ADJ_SHP, name = NULL) +
  scale_y_discrete(labels = lab_outcome) +
  facet_grid(group ~ contrast, scales = "free_y", space = "free_y", switch = "y") +
  labs(x = "Difference from high income (SD, adjusted)", y = NULL,
       title = "Income-group effects with and without adjustment for diversity",
       caption = paste0(MODEL_TXT, ", alone or + Shannon or + richness; 95% CI. All fits on the same ",
                        nrow(d), " samples.\nUpper-middle: China (", n_inc[["Upper-middle"]],
                        "). Lower-middle: India, Cameroon (", n_inc[["Lower-middle"]],
                        "). Low: Madagascar (", n_inc[["Low"]], "). High: ", n_inc[["High"]], ".")) +
  theme(strip.placement = "outside", strip.text.y.left = element_text(angle = 0, size = 8.5),
        panel.grid.major.y = element_blank())
save(p, "forest_income_diversity", 12, 8.5)

cat("figures written to", FIG, "\n")
