#!/usr/bin/env Rscript
# Figures for the blood pressure analysis. Reads the tables osmo_bp.R wrote and the gene sets
# from osmo_covariates.R.
#
# Output: <dir>/figures/*.pdf
#   bp_vs_nacl            SBP and DBP against the osmotolerant and osmosensitive sets and their ratio
#   forest_bp             mmHg per SD of each gene / sum: main model and + Shannon
#   forest_bp_study       the sums per study and pooled, with the heterogeneity p
#   forest_hypertension   odds ratio per SD for BP >= 140/90 and for diagnosed hypertension (FengQ_2015)
#
#   Rscript scripts/03_analysis/osmo_bp_plots.R [results/osmo_bp] [results/osmo_covariates]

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
DIR <- if (length(args) >= 1) args[1] else "results/osmo_bp"
COV <- if (length(args) >= 2) args[2] else "results/osmo_covariates"
FIG <- file.path(DIR, "figures")
dir.create(FIG, showWarnings = FALSE, recursive = TRUE)

d    <- read_tsv(file.path(DIR, "samples.tsv"), show_col_types = FALSE, guess_max = 1e5)
lmb  <- read_tsv(file.path(DIR, "lm_bp.tsv"), show_col_types = FALSE)
pst  <- read_tsv(file.path(DIR, "lm_bp_study.tsv"), show_col_types = FALSE)
ht   <- read_tsv(file.path(DIR, "logit_hypertension.tsv"), show_col_types = FALSE)
sets <- read_tsv(file.path(COV, "nacl_gene_sets.tsv"), show_col_types = FALSE)

theme_set(theme_Publication())
save <- function(p, name, w, h) ggsave(file.path(FIG, paste0(name, ".pdf")), p, width = w, height = h, bg = "white")

BP_LAB <- c(sbp = "Systolic BP", dbp = "Diastolic BP")
STUDIES <- sort(unique(d$study_name))
STUDY_COL <- setNames(c("#257de0", "#ec4647", "#2a9d8f", "#e9a23b")[seq_along(STUDIES)], STUDIES)
study_n <- d %>% count(study_name, country) %>%
  mutate(label = sprintf("%s (%s, n=%d)", study_name, country, n))
STUDY_LAB <- setNames(study_n$label, study_n$study_name)
HAS_HELIUS <- "HELIUS" %in% STUDIES
MODEL_TXT <- paste0("Model: BP ~ gene (SD) + depth", if (HAS_HELIUS) " + antihypertensives (HELIUS)",
                    " + study (not adjusted for age, sex, BMI or ethnicity)")
N_TXT <- sprintf("%d samples with BP from %d studies (coarse BP excluded: ZhuF_2020, 26%% at exactly 120/80;\nQinJ_2012, all values end in 0 or 5)%s",
                 nrow(d), length(STUDIES),
                 if (HAS_HELIUS) sprintf(". HELIUS: follow-up visit, %d of %d on antihypertensives; treatment not recorded in cMD.",
                                         sum(d$antiht[d$study_name == "HELIUS"]), sum(d$study_name == "HELIUS"))
                 else "; antihypertensive treatment not recorded.")

# outcome grouping and order as in osmo_covariates_plots.R
SUMS <- c("osmo_sum", "nacl_up", "nacl_down", "nacl_ratio", "nacl_up_all", "nacl_down_all")
modelled <- unique(lmb$outcome)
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

# ---- BP against the NaCl sets -------------------------------------------------------
set_lab <- c(nacl_up = "Osmotolerant set\n(log10 RPM)", nacl_down = "Osmosensitive set\n(log10 RPM)",
             nacl_ratio = "log2 osmotolerant /\nosmosensitive")
sc <- d %>%
  transmute(sample_id, study_name, sbp, dbp,
            nacl_up = log10(nacl_up), nacl_down = log10(nacl_down), nacl_ratio) %>%
  pivot_longer(names(set_lab), names_to = "outcome", values_to = "x") %>%
  pivot_longer(c(sbp, dbp), names_to = "bp", values_to = "y") %>%
  mutate(outcome = factor(set_lab[outcome], set_lab), bp = factor(BP_LAB[bp], BP_LAB))
stat_lab <- lmb %>% filter(adjustment == "main", outcome %in% names(set_lab)) %>%
  transmute(outcome = factor(set_lab[outcome], set_lab), bp = factor(BP_LAB[bp], BP_LAB),
            label = sprintf("%+.1f mmHg/SD, p = %.2g", beta, p))
p <- ggplot(sc, aes(x, y)) +
  geom_point(aes(colour = study_name), size = 1, alpha = 0.6) +
  geom_smooth(method = "lm", formula = y ~ x, colour = "black", linewidth = 0.8, se = TRUE) +
  geom_text(data = stat_lab, aes(label = label), x = -Inf, y = Inf, hjust = -0.04, vjust = 1.4,
            size = 3, inherit.aes = FALSE) +
  scale_colour_manual(values = STUDY_COL, labels = STUDY_LAB, name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) +
  facet_grid(bp ~ outcome, scales = "free", switch = "both") +
  labs(x = NULL, y = "mmHg", title = "Blood pressure against the NaCl-model gene sets",
       caption = paste0("Line: unadjusted linear fit over all samples, with 95% band. Numbers: within-study estimate.\n",
                        MODEL_TXT, ".\nOsmotolerant: ", set_names("nacl_up"), ". Osmosensitive: ",
                        set_names("nacl_down"), ".")) +
  guides(colour = guide_legend(nrow = 2, override.aes = list(size = 2.5, alpha = 1))) +
  theme(strip.placement = "outside")
save(p, "bp_vs_nacl", 10, 7.5)

# ---- forest: mmHg per SD, three models ----------------------------------------------
ADJ_LAB <- c(main = "Main model", shannon = "+ Shannon")
ADJ_COL <- c("Main model" = "black", "+ Shannon" = "#257de0")
ADJ_SHP <- c("Main model" = 16, "+ Shannon" = 17)
fb <- lmb %>% order_outcomes() %>%
  mutate(adjustment = factor(ADJ_LAB[adjustment], ADJ_LAB), bp = factor(BP_LAB[bp], BP_LAB))
q_hits <- lmb %>% filter(adjustment == "main", q < 0.05) %>% arrange(p) %>%
  mutate(t = sprintf("%s (%s)", lab_outcome(outcome), toupper(bp)))
q_txt <- if (nrow(q_hits)) paste("FDR q < 0.05 in the main model:", paste(q_hits$t, collapse = ", ")) else
  "No association has FDR q < 0.05 in the main model."
pd <- position_dodge(width = 0.7)
p <- ggplot(fb, aes(beta, outcome, colour = adjustment, shape = adjustment)) +
  geom_vline(xintercept = 0, colour = "grey40") +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = 0, linewidth = 0.5, orientation = "y", position = pd) +
  geom_point(size = 1.9, position = pd) +
  scale_colour_manual(values = ADJ_COL, name = NULL) +
  scale_shape_manual(values = ADJ_SHP, name = NULL) +
  scale_y_discrete(labels = lab_outcome) +
  facet_grid(group ~ bp, scales = "free_y", space = "free_y", switch = "y") +
  labs(x = "mmHg per SD of gene abundance", y = NULL,
       title = "Osmoadaptation genes and blood pressure",
       caption = paste0("Gene: standardised log10 RPM (ratio: log2); 95% CI. ", MODEL_TXT, ".\n",
                        N_TXT, "\n", q_txt)) +
  theme(strip.placement = "outside", strip.text.y.left = element_text(angle = 0, size = 8.5),
        panel.grid.major.y = element_blank())
save(p, "forest_bp", 10, 8.5)

# ---- forest: per study --------------------------------------------------------------
fs <- pst %>% filter(outcome %in% SUMS) %>%
  mutate(study = factor(ifelse(study == "Pooled", "Pooled", STUDY_LAB[study]), rev(c(STUDY_LAB, "Pooled"))),
         outcome = factor(lab_outcome(outcome), lab_outcome(SUMS)), bp = factor(BP_LAB[bp], BP_LAB),
         pooled = study == "Pooled")
het_lab <- fs %>% distinct(outcome, bp, p_het) %>% mutate(label = sprintf("p het = %.2f", p_het))
p <- ggplot(fs, aes(beta, study)) +
  geom_vline(xintercept = 0, colour = "grey40") +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = 0, linewidth = 0.6, orientation = "y") +
  geom_point(aes(shape = pooled), size = 2.2, fill = "black") +
  geom_text(data = het_lab, aes(label = label), x = Inf, y = -Inf, hjust = 1.05, vjust = -0.6,
            size = 2.8, inherit.aes = FALSE) +
  scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 23), guide = "none") +
  facet_grid(outcome ~ bp, switch = "y", labeller = labeller(outcome = label_wrap_gen(16))) +
  labs(x = "mmHg per SD of gene abundance", y = NULL,
       title = "Gene sums and blood pressure by study",
       caption = paste0("Per study: BP ~ gene (SD) + depth", if (HAS_HELIUS) " (HELIUS: + antihypertensives)",
                        ". Pooled: + study. Not adjusted for age, sex or BMI. 95% CI.\n",
                        "p het: gene x study interaction (F test).")) +
  theme(strip.placement = "outside", strip.text.y.left = element_text(angle = 0, size = 8.5),
        axis.text.y = element_text(size = 8), panel.grid.major.y = element_blank())
save(p, "forest_bp_study", 11, 11)

# ---- forest: hypertension -----------------------------------------------------------
ht_n <- ht %>% distinct(definition, label, n, events) %>%
  mutate(strip = sprintf("%s\n(%d of %d)", label, events, n))
fh <- ht %>% order_outcomes() %>% left_join(select(ht_n, definition, strip), by = "definition") %>%
  mutate(strip = factor(strip, ht_n$strip))
p <- ggplot(fh, aes(or, outcome)) +
  geom_vline(xintercept = 1, colour = "grey40") +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = 0, linewidth = 0.7, orientation = "y") +
  geom_point(aes(fill = q < 0.05), shape = 21, size = 2.6, stroke = 0.8) +
  scale_fill_manual(values = c(`TRUE` = "black", `FALSE` = "white"), labels = c("q >= 0.05", "q < 0.05"),
                    name = NULL, drop = FALSE) +
  scale_x_log10() +
  scale_y_discrete(labels = lab_outcome) +
  facet_grid(group ~ strip, scales = "free_y", space = "free_y", switch = "y") +
  labs(x = "Odds ratio per SD of gene abundance (log scale)", y = NULL, title = "Osmoadaptation genes and hypertension",
       caption = paste0("Logistic regression; 95% Wald CI. BP >= 140/90: measured, in the BP studies; ",
                        "+ depth, ", if (HAS_HELIUS) "antihypertensives (HELIUS), ", "study.\nFengQ_2015: hypertension as recorded diagnosis ",
                        "(no BP values; controls of a colorectal cancer study); + depth. Not adjusted for age, sex or BMI.")) +
  theme(strip.placement = "outside", strip.text.y.left = element_text(angle = 0, size = 8.5),
        panel.grid.major.y = element_blank())
save(p, "forest_hypertension", 10, 8.5)

cat("figures written to", FIG, "\n")
