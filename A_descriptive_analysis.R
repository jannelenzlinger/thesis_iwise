# =============================================================================
# descriptive_analysis.R
# Sample description, descriptive figures and tables (Results 3.1-3.3)
#
#   0  Packages
#   1  Data and analytic samples
#   2  Settings and helpers
#   3  Sample: exclusion flow, kept vs dropped
#   4  Figures: histograms (a)/(b), IWISE without zeros, heatmap FLI x income
#   5  Country overview: countries per income group
#   6  Descriptive tables: Table 1a/1b, IWISE and outcome distributions,
#      correlation, country table, Table 2a/2b, Table 3 (= old Table A), Table B
#   7  Model tables: Table 4 (IWISE OR), Table 5 (country-level covariates),
#      country ORs by income group
#   8  Unfinished: missing IWISE items (placeholder)
#
#   Weights: all descriptive %, means, SDs and medians use the population
#   projection weights (projectionwgt_svy_yr, READ_ME). n is unweighted.
#   Figures: 600 dpi PNG via ragg (sharp text, keeps the font) in figures/.
#   Tables:  Word (.docx), CSV and LaTeX in tables/.
#
#   Run from a fresh R session (Session -> Restart R). Install missing packages
#   BEFORE running the script, never in the middle of it (this mixes package
#   versions in memory and breaks ggplot2).
# =============================================================================


# ---- 0. PACKAGES -------------------------------------------------------------
# Install once, in a separate session if needed:
# install.packages(c("tidyverse", "patchwork", "survey", "gtsummary", "wCorr",
#                    "flextable", "officer", "ordinal", "ragg", "scales"))
library(tidyverse)                                          # dplyr, tidyr, ggplot2, readr
library(patchwork)                                          # combine figures (a)/(b)
library(survey)                                             # weighted Table 1
library(gtsummary)                                          # Table 1
library(wCorr)                                              # weighted Spearman correlation
library(flextable)                                          # Word tables
library(ordinal)                                            # read the clmm models (Tables 4 and 5)


# ---- 1. DATA AND ANALYTIC SAMPLES --------------------------------------------
setwd("Q:/Abteilungsprojekte/Sandec/7_PHIC/02-Projects/P07-GLO-IWISE/P07-03-Analysis")

d.csv <- read.csv("IWISE_all.csv", header = TRUE, sep = ",")   # raw file (country overview, Section 5)
summary(d.csv)

list2env(readRDS("data/iwise_data_prepared.rds"), envir = globalenv())   # d.iwise, d.fl, d.inc, v.model.* from 05
# d.iwise, d.fl and d.inc stay UNFILTERED (needed for the exclusion flow).
# All descriptive results use the analytic samples below.

dir.create("figures", showWarnings = FALSE)
dir.create("tables",  showWarnings = FALSE)

v.pw <- "projectionwgt_svy_yr"                              # projection weight (descriptives only)

# IWISE categories from the NON-imputed score (WIcat4 uses the imputed score).
# Cut-offs as in the Methods (Young et al.): 0-2, 3-11, 12-23, 24-36.
make_iwise_cat <- function(x) cut(x, breaks = c(-Inf, 2, 11, 23, Inf),
                                  labels = c("No-to-marginal (0-2)", "Low (3-11)",
                                             "Moderate (12-23)", "High (24-36)"))

# Analytic samples = the model samples (complete cases from 05)
samples <- list(FLI = filter(d.fl, cc), Income = filter(d.inc, cc)) %>%
  lapply(function(d) d %>%
           mutate(w         = .data[[v.pw]],                # projection weight
                  iwise_cat = make_iwise_cat(iwisescore),
                  iwise12   = iwisescore >= 12))            # moderate-to-high water insecurity

stopifnot(v.pw %in% names(samples$FLI), v.pw %in% names(samples$Income))   # weight must be in the frames
sapply(samples, function(d) c(n = nrow(d), na_weight = sum(is.na(d$w))))   # na_weight should be 0
sapply(samples, nrow)                                       # should be 73,109 and 83,075


# ---- 2. SETTINGS AND HELPERS --------------------------------------------------
font    <- "sans"                                           # same font as the other figures
page_w  <- 6.3                                              # text width in inches (A4, 2.5 cm margins)

# Colours: MetBrewer "Archambault"
col_cat     <- c("#ab3329", "#ed968c", "#f9d14a", "#88a0dc", "#381a61")   # 5 categories, lowest -> highest
col_purple  <- col_cat[5]                                   # dark purple
purple_tint <- colorRampPalette(c("white", col_purple))(100)   # lighter versions of the purple
col_iw      <- col_purple                                   # IWISE bars

# Theme for the descriptive figures (no titles; (a)/(b) tags via patchwork)
theme_desc <- theme_minimal(base_size = 14, base_family = font) +
  theme(panel.grid          = element_blank(),
        panel.grid.major.y  = element_line(colour = "grey90", linewidth = 0.3),
        axis.line.x         = element_line(colour = "black"),
        axis.ticks.x        = element_line(colour = "black"),
        axis.text           = element_text(colour = "black", size = 12),
        axis.title          = element_text(colour = "black", size = 13),
        plot.title          = element_text(colour = "black", face = "bold", size = 15, hjust = 0.5),
        plot.title.position = "plot")

y_counts <- scale_y_continuous(labels = scales::label_comma(),       # 10,000 instead of 1e+04
                               expand = expansion(mult = c(0, 0.05)))   # bars start at 0

save_fig <- function(file, plot, width, height, scale = 1) {         # 600 dpi PNG with ragg
  ggsave(file.path("figures", file), plot, width = width, height = height, scale = scale,
         dpi = 600, bg = "white", device = ragg::agg_png)
}

pct <- function(x) paste0(round(100 * x), "%")             # 0.153 -> "15%"

text_on <- function(fill) {                                 # white or black text, whichever is more readable
  rgb <- grDevices::col2rgb(fill) / 255
  lin <- ifelse(rgb <= 0.04045, rgb / 12.92, ((rgb + 0.055) / 1.055)^2.4)
  L   <- colSums(lin * c(0.2126, 0.7152, 0.0722))
  ifelse(1.05 / (L + 0.05) >= (L + 0.05) / 0.05, "white", "black")
}

# Weighted statistics
wmean  <- function(x, w) sum(w * x) / sum(w)
wsd    <- function(x, w) sqrt(sum(w * (x - wmean(x, w))^2) / sum(w))
wquant <- function(x, w, p) {                               # weighted quantile (median: p = 0.5)
  o <- order(x); cw <- cumsum(w[o]) / sum(w)
  x[o][which(cw >= p)[1]]
}

fmt_n <- function(n) format(n, big.mark = ",")              # 73109 -> "73,109"


# ---- 3. SAMPLE: EXCLUSION FLOW -----------------------------------
# Counts each exclusion step in order: a respondent is counted only at the
# FIRST step that removes them, so the steps add up to the final N.
# Uses the unfiltered d.iwise and the model variable lists from 05.
stopifnot(all(v.model.fl  %in% names(d.iwise)),             # if this stops, swap in the uncentred names
          all(v.model.inc %in% names(d.iwise)))

# 3a. Full dataset
d.iwise %>% summarise(n = n(),
                      countries     = n_distinct(country_name),
                      country_years = n_distinct(country_year))
d.iwise %>% filter(country_year == 19) %>% count(country_name)   # check: 19 = Palestine 2025

# 3b. Flow function
flow <- function(data, steps) {
  keep <- rep(TRUE, nrow(data))
  out  <- tibble(step = "Full dataset", n_excluded = NA_integer_,
                 n_remaining = nrow(data),
                 countries   = n_distinct(data$country_name))
  for (s in names(steps)) {
    drop <- keep & steps[[s]]                               # newly excluded at this step
    keep <- keep & !steps[[s]]
    out  <- add_row(out, step = s, n_excluded = sum(drop),
                    n_remaining = sum(keep),
                    countries   = n_distinct(data$country_name[keep]))
  }
  list(table = out, keep = keep)
}

# 3c. Exclusions for both samples
shared <- with(d.iwise, list(
  "Palestine 2025 (no weights)" = country_year %in% 19,
  "Venezuela (no GDP)"          = country_name %in% "Venezuela, RB",
  "Argentina (outdated JMP)"    = country_name %in% "Argentina",
  "Missing IWISE item(s)"       = is.na(iwisescore)
))

# 3d. FLI sample
fl <- flow(d.iwise, c(shared, with(d.iwise, list(
  "Egypt (FLI not fielded)"   = country_name %in% "Egypt, Arab Rep.",
  "Morocco (FLI not fielded)" = country_name %in% "Morocco",
  "Missing FLI"               = is.na(FLI_3item)
)), list(
  "Missing covariates" = !complete.cases(select(d.iwise, all_of(v.model.fl)))
)))
fl$table

# 3e. Income quintile sample
inc <- flow(d.iwise, c(shared, with(d.iwise, list(
  "Zimbabwe (no income quintiles)" = country_name %in% "Zimbabwe",
  "Missing income quintile"        = is.na(INCOME_5)
)), list(
  "Missing covariates" = !complete.cases(select(d.iwise, all_of(v.model.inc)))
)))
inc$table

# 3f. Full country sizes (for the text)
d.iwise %>%
  filter(country_name %in% c("Argentina", "Venezuela, RB", "Zimbabwe",
                             "Egypt, Arab Rep.", "Morocco", "India") |
         country_year %in% 19) %>%
  count(country_name, country_year)

# 3g. India: FLI loss
d.iwise %>%
  filter(country_name == "India", !is.na(iwisescore)) %>%
  summarise(n = n(),
            missing_fli = sum(is.na(FLI_3item)),
            pct_missing = round(100 * mean(is.na(FLI_3item)), 1))

# 3h. Check against the model samples (should match 73,109 and 83,075)
c(fli = sum(fl$keep), income = sum(inc$keep))
c(fli = sum(d.fl$cc), income = sum(d.inc$cc))

# 3i. IWISE: kept vs dropped (respondents with an IWISE score; UNWEIGHTED means)
iwise_gap <- function(keep) {
  d.iwise %>%
    mutate(kept = keep) %>%
    filter(!is.na(iwisescore)) %>%
    group_by(kept) %>%
    summarise(n = n(), mean_iwise = round(mean(iwisescore), 2), .groups = "drop")
}
iwise_gap(fl$keep)
iwise_gap(inc$keep)


# ---- 4. FIGURES ---------------------------------------------------------------
# All counts are UNWEIGHTED numbers of respondents (say so in the captions).

# 4a. Building blocks (no titles: panels are tagged (a), (b))
hist_iwise <- function(d, xlab) {
  ggplot(d, aes(iwisescore)) +
    geom_histogram(binwidth = 1, boundary = -0.5, fill = col_iw,
                   colour = "white", linewidth = 0.2) +    # one bar per score, 0 to 36
    geom_vline(xintercept = 12, linetype = "dashed", colour = "grey30", linewidth = 0.6) +   # cut-off
    scale_x_continuous(breaks = seq(0, 36, 6), expand = c(0.01, 0)) +
    y_counts +
    labs(x = xlab, y = "Number of respondents") +
    theme_desc
}

bar_cat <- function(d, var, xlab, labels = waiver()) {
  ggplot(d, aes(factor(.data[[var]]), fill = factor(.data[[var]]))) +
    geom_bar(width = 0.75) +
    scale_fill_manual(values = col_cat, guide = "none") +  # same colours as Figure 1
    scale_x_discrete(labels = labels) +
    y_counts +
    labs(x = xlab, y = "Number of respondents") +
    theme_desc
}

tags_ab <- function(p, caption) {                           # (a), (b) tags and a left-aligned caption
  p + plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")",
                      caption = caption,
                      theme = theme(plot.caption = element_text(hjust = 0, size = 11, family = font))) &
    theme(plot.tag = element_text(face = "bold", size = 14, family = font))
}

# 4b. Panels
p_iw_fl  <- hist_iwise(samples$FLI,    "IWISE score (Financial Life Index sample)")
p_iw_inc <- hist_iwise(samples$Income, "IWISE score (income quintile sample)")
p_fl     <- bar_cat(samples$FLI,    "FLI_3item", "Financial Life Index")
p_inc    <- bar_cat(samples$Income, "INCOME_5",  "Income quintile", labels = paste0("Q", 1:5))

# Full page width, flat format (same size for all four)
save_fig("appendix_hist_iwise_fli.png",    p_iw_fl,  width = page_w, height = 3.5, scale = 1.3)
save_fig("appendix_hist_iwise_income.png", p_iw_inc, width = page_w, height = 3.5, scale = 1.3)
save_fig("appendix_hist_fli.png",          p_fl,     width = page_w, height = 3.5, scale = 1.3)
save_fig("appendix_hist_income.png",       p_inc,    width = page_w, height = 3.5, scale = 1.3)

# 4c. FLI sample: (a) IWISE above (b) FLI categories
p_fl_ab  <- tags_ab(p_iw_fl  / p_fl,  NULL)    # (a)/(b) tags, no caption
p_fl_ab

save_fig("fig1_hist_iwise_fli_half.png",    p_fl_ab,  width = page_w / 2, height = 3.9, scale = 1.8)   # half page width

save_fig("fig1_hist_iwise_fli.png", p_fl_ab, width = 7, height = 8.5)

# 4d. IWISE, FLI sample, without zeros
d.nz <- filter(samples$FLI, iwisescore > 0)                 # only respondents with a score above 0
c(all = nrow(samples$FLI), zero = sum(samples$FLI$iwisescore == 0), above_zero = nrow(d.nz))   # for the caption

p_iw_nz <- ggplot(d.nz, aes(iwisescore)) +
  geom_histogram(binwidth = 1, boundary = 0.5, fill = col_iw,
                 colour = "white", linewidth = 0.2) +      # one bar per score, 1 to 36
  geom_vline(xintercept = 12, linetype = "dashed", colour = "grey30", linewidth = 0.6) +
  scale_x_continuous(breaks = c(1, seq(6, 36, 6)), expand = c(0.01, 0)) +
  y_counts +
  labs(x = "IWISE score (1\u201336), FLI sample, respondents scoring above 0",
       y = "Number of respondents") +
  theme_desc
p_iw_nz
save_fig("appendix_hist_iwise_fli_no_zeros.png", p_iw_nz, width = 7, height = 4)

# 4e. Heatmap FLI x income quintile (separate figure, not stacked)
# Tile = share of each FLI category WITHIN an income quintile (projection
# weights; each column sums to 100%). Sample: FLI sample with an income quintile.
d.both <- samples$FLI %>%
  filter(!is.na(INCOME_5)) %>%
  mutate(INCOME_5  = factor(INCOME_5,  ordered = TRUE),
         FLI_3item = factor(FLI_3item, ordered = TRUE))
n_both <- nrow(d.both)
n_both                                                      # sample size (caption)

tab_fi <- d.both %>%
  count(INCOME_5, FLI_3item, wt = w) %>%                    # weighted count per combination
  group_by(INCOME_5) %>%
  mutate(share = n / sum(n)) %>%                            # share within each quintile
  ungroup()

rho <- weightedCorr(as.integer(d.both$FLI_3item), as.integer(d.both$INCOME_5),
                    method = "Spearman", weights = d.both$w)   # weighted rank correlation (also Section 6e)
rho

heat_lo  <- purple_tint[10]                                 # light purple = small share
heat_hi  <- col_purple                                      # dark purple = large share
heat_lim <- c(0, max(tab_fi$share))
heat_col <- scales::col_numeric(c(heat_lo, heat_hi), domain = heat_lim)   # same mapping as the fill scale
tab_fi   <- mutate(tab_fi, txt_col = text_on(heat_col(share)))            # readable text on each tile

p_heat <- ggplot(tab_fi, aes(INCOME_5, FLI_3item, fill = share)) +
  geom_tile(colour = "white", linewidth = 0.8) +
  geom_text(aes(label = pct(share), colour = txt_col), size = 3.4, family = font) +
  scale_fill_gradient(low = heat_lo, high = heat_hi, limits = heat_lim, guide = "none") +   # no legend
  scale_colour_identity() +
  scale_x_discrete(labels = function(x) paste0("Q", seq_along(x)), expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  labs(x = "Income quintile (Q1 = poorest, Q5 = richest)",
       y = "Financial Life Index category") +
  coord_fixed() +
  theme_minimal(base_family = font) +
  theme(panel.grid   = element_blank(),
        axis.text    = element_text(size = 11, colour = "black"),
        axis.title   = element_text(size = 11, colour = "black"),
        plot.caption = element_text(hjust = 0.5, face = "italic", size = 10))
p_heat
save_fig("fig2_fli_income_heatmap.png",       p_heat, width = page_w,     height = 4.2, scale = 1.4)   # page width
save_fig("fig2_fli_income_heatmap_small.png", p_heat, width = page_w / 2, height = 3.6, scale = 1.4)   # half width


# ---- 5. COUNTRY OVERVIEW: COUNTRIES PER INCOME GROUP --------------------------
# Countries in the analytic samples (FLI or income quintile sample), by World
# Bank income group. 74 countries: Egypt and Morocco only in the FLI sample,
# Zimbabwe only in the income quintile sample.
inc_lev <- c("Low income", "Lower middle income", "Upper middle income", "High income")

country_lvl <- bind_rows(samples) %>%                       # both samples together
  distinct(country_name, country_income_group) %>%          # one row per country
  mutate(country_income_group = factor(country_income_group, levels = inc_lev))

nrow(country_lvl)                                           # check: 74 countries
table(country_lvl$country_income_group, useNA = "ifany")    # check: no NA (else labels differ from inc_lev)

p_cty <- ggplot(country_lvl, aes(x = country_income_group)) +
  geom_bar(fill = col_purple, colour = "white") +
  geom_text(stat = "count", aes(label = after_stat(count)), vjust = -0.5, size = 3.5) +
  labs(x = "World Bank income group", y = "Number of countries") +
  theme_desc +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))
p_cty
save_fig("distribution_countries_income.png", p_cty, width = 8, height = 5, scale = 0.9)


# ---- 6. DESCRIPTIVE TABLES ----------------------------------------------------

# 6a. Table 1a/1b: sample characteristics by water insecurity category
# Weighted % (unweighted n) per IWISE category, plus an overall column.
v.tab1 <- c("female", "age_gp_profile", "maritalstatus", "education",
            "employment", "urban_imp", "hhsize", "INDEX_FS")

table1 <- function(d, outcome) {
  des <- svydesign(ids = ~1, weights = ~w, data = d)        # weights only (no PSU/strata available)
  tbl_svysummary(des, by = iwise_cat,
                 include = any_of(c(v.tab1, outcome)),
                 type = list(any_of("INDEX_FS") ~ "categorical"),
                 statistic = list(all_categorical() ~ "{p}% ({n_unweighted})",
                                  all_continuous()  ~ "{mean} ({sd})"),
                 digits = list(all_categorical() ~ c(1, 0))) %>%
    add_overall() %>%
    modify_header(all_stat_cols() ~ "**{level}**\nn = {n_unweighted}")
}

t1.fl  <- table1(samples$FLI,    "FLI_3item")
t1.inc <- table1(samples$Income, "INCOME_5")
t1.fl
t1.inc                                             # preview (opens the viewer)

save_docx <- function(tbl, file, title) {
  as_flex_table(tbl) %>%
    set_caption(title) %>%
    font(fontname = "Times New Roman", part = "all") %>%
    fontsize(size = 9, part = "all") %>%
    autofit() %>%
    save_as_docx(path = file)
}
save_docx(t1.fl,  "tables/table1_fli.docx",    "Table 1a. Sample characteristics, Financial Life Index sample")
save_docx(t1.inc, "tables/table1_income.docx", "Table 1b. Sample characteristics, income quintile sample")
write.csv(as_tibble(t1.fl),  "tables/table1_fli.csv",    row.names = FALSE)
write.csv(as_tibble(t1.inc), "tables/table1_income.csv", row.names = FALSE)
writeLines(as_kable(t1.fl,  format = "latex", booktabs = TRUE), "tables/table1_fli.tex")
writeLines(as_kable(t1.inc, format = "latex", booktabs = TRUE), "tables/table1_income.tex")

# 6b. IWISE distribution
iwise_summary <- function(d) {
  d %>% summarise(n        = n(),                           # unweighted
                  mean     = wmean(iwisescore, w),
                  sd       = wsd(iwisescore, w),
                  median   = wquant(iwisescore, w, 0.5),
                  p25      = wquant(iwisescore, w, 0.25),
                  p75      = wquant(iwisescore, w, 0.75),
                  pct_ge12 = 100 * wmean(iwise12, w),       # moderate-to-high
                  .groups  = "drop")
}
bind_rows(lapply(samples, iwise_summary), .id = "sample") %>%   # overall, per sample
  mutate(across(where(is.double), ~ round(.x, 2)))

bind_rows(lapply(samples, function(d) d %>%                 # four categories, per sample
  group_by(iwise_cat) %>%
  summarise(n = n(), w = sum(w), .groups = "drop") %>%
  mutate(pct = round(100 * w / sum(w), 1)) %>% select(-w)), .id = "sample")

samples$FLI %>% group_by(country_income_group) %>% iwise_summary() %>%   # by World Bank income group
  mutate(across(where(is.double), ~ round(.x, 2)))

# 6c. Outcome distributions
wtab <- function(d, var) {                                  # weighted % per category
  d %>% group_by(category = .data[[var]]) %>%
    summarise(n = n(), w = sum(w), .groups = "drop") %>%
    mutate(pct = round(100 * w / sum(w), 1)) %>% select(-w)
}
wtab(samples$FLI,    "FLI_3item")
wtab(samples$Income, "INCOME_5")
table(samples$FLI$FLI_3item)                                # number of people per FLI category

samples$Income %>%                                          # income quintiles: unweighted vs weighted %
  group_by(INCOME_5) %>%
  summarise(n = n(), weighted = sum(w), .groups = "drop") %>%
  mutate(pct_unweighted = round(100 * n / sum(n), 1),
         pct_weighted   = round(100 * weighted / sum(weighted), 1)) %>%
  select(INCOME_5, n, pct_unweighted, pct_weighted)

# 6d. Outcomes by water insecurity category (row %, unadjusted)
by_wi <- function(d, var) {
  d %>% group_by(iwise_cat, category = .data[[var]]) %>%
    summarise(w = sum(w), .groups = "drop_last") %>%
    mutate(pct = round(100 * w / sum(w), 1)) %>%
    select(-w) %>%
    pivot_wider(names_from = category, values_from = pct)
}
xt.fl  <- by_wi(samples$FLI,    "FLI_3item");  xt.fl
xt.inc <- by_wi(samples$Income, "INCOME_5");   xt.inc
write.csv(xt.fl,  "tables/fli_by_iwise_cat.csv",    row.names = FALSE)
write.csv(xt.inc, "tables/income_by_iwise_cat.csv", row.names = FALSE)

# 6e. Correlation between the two outcomes (FLI sample with an income quintile)
n_both                                                      # computed in 4g
rho                                                         # weighted Spearman, computed in 4g

# 6f. Country table (appendix): n, weighted IWISE, % moderate-to-high, country covariates
# DALYs vary by age and sex within a country, so they are averaged with the weights.
v.ctx.desc <- c("gdp_pc_ppp", "bas_rate_pp", "daly_enteric_model")   # UNCENTRED covariates
cy_in <- union(samples$FLI$country_year, samples$Income$country_year)   # in either sample

cy_table <- d.iwise %>%
  filter(country_year %in% cy_in, !is.na(iwisescore)) %>%  # respondents with an IWISE score
  mutate(w = .data[[v.pw]], iwise12 = iwisescore >= 12) %>%
  group_by(country_year, country_name) %>%
  summarise(n        = n(),
            iwise    = round(wmean(iwisescore, w), 1),
            pct_ge12 = round(100 * wmean(iwise12, w), 1),
            across(any_of(v.ctx.desc), ~ round(wmean(.x, w), 2)),
            .groups  = "drop") %>%
  arrange(country_name)
print(cy_table, n = Inf)
write.csv(cy_table, "tables/appendix_country_years.csv", row.names = FALSE)
# 74 countries (Egypt and Morocco: FLI only; Zimbabwe: income only).
# n = respondents with an IWISE score, before covariate exclusions.

cy_table %>% summarise(across(c(iwise, pct_ge12, any_of(v.ctx.desc)),   # summary across countries
                              list(median = median, min = min, max = max)))

# 6g. Table 2a/2b: IWISE distribution by World Bank income group
inc_lev <- c("Low income", "Lower middle income", "Upper middle income", "High income")
table(samples$FLI$country_income_group, useNA = "ifany")    # check: labels must match inc_lev, no NA

pct_cat <- function(cat, w, l) sprintf("%.1f", 100 * wmean(cat == l, w))   # weighted % in category l

iwise_dist_row <- function(d) {
  d %>% summarise(
    n                    = n(),                             # unweighted
    Countries            = n_distinct(country_year),        # = countries (one survey per country)
    `Mean (SD)`          = sprintf("%.1f (%.1f)", wmean(iwisescore, w), wsd(iwisescore, w)),
    `Median (IQR)`       = sprintf("%g (%g\u2013%g)", wquant(iwisescore, w, 0.5),
                                   wquant(iwisescore, w, 0.25), wquant(iwisescore, w, 0.75)),
    `Score \u226512 (%)` = sprintf("%.1f", 100 * wmean(iwise12, w)),
    `No-to-marginal (%)` = pct_cat(iwise_cat, w, levels(iwise_cat)[1]),
    `Low (%)`            = pct_cat(iwise_cat, w, levels(iwise_cat)[2]),
    `Moderate (%)`       = pct_cat(iwise_cat, w, levels(iwise_cat)[3]),
    `High (%)`           = pct_cat(iwise_cat, w, levels(iwise_cat)[4]),
    .groups = "drop")
}

iwise_dist_table <- function(d) {
  d <- d %>% mutate(`Income group` = factor(country_income_group, levels = inc_lev))
  bind_rows(iwise_dist_row(d) %>% mutate(`Income group` = "All"),   # overall row first
            d %>% group_by(`Income group`) %>% iwise_dist_row() %>%
              mutate(`Income group` = as.character(`Income group`))) %>%
    relocate(`Income group`)
}

it.fl  <- iwise_dist_table(samples$FLI);    it.fl
it.inc <- iwise_dist_table(samples$Income); it.inc
write.csv(it.fl,  "tables/iwise_by_income_group_fli.csv",    row.names = FALSE)
write.csv(it.inc, "tables/iwise_by_income_group_income.csv", row.names = FALSE)

save_iwise_docx <- function(tab, file, title) {
  flextable(tab) %>%
    set_caption(title) %>%
    bold(i = 1, part = "body") %>%                          # "All" row in bold
    hline(i = 1, part = "body") %>%
    font(fontname = "Times New Roman", part = "all") %>%
    fontsize(size = 9, part = "all") %>%
    add_footer_lines(paste("Percentages, means, SDs, medians and IQRs weighted with population",
                           "projection weights; n unweighted. IWISE categories: no-to-marginal 0\u20132,",
                           "low 3\u201311, moderate 12\u201323, high 24\u201336.")) %>%
    autofit() %>%
    save_as_docx(path = file)
}
save_iwise_docx(it.fl,  "tables/iwise_by_income_group_fli.docx",
                "Table 2a. IWISE score distribution by World Bank income group, Financial Life Index sample")
save_iwise_docx(it.inc, "tables/iwise_by_income_group_income.docx",
                "Table 2b. IWISE score distribution by World Bank income group, income quintile sample")

# 6h. Table 3 (thesis; old "Table A") and Table B: IWISE mean (SD) by characteristic and outcome
fmt_iw <- function(x, w) sprintf("%.1f (%.1f)", wmean(x, w), wsd(x, w))

iwise_by <- function(d, var) {                              # n and weighted IWISE mean (SD) per level
  d %>%
    group_by(level = factor(.data[[var]])) %>%
    summarise(n = fmt_n(n()), iw = fmt_iw(iwisescore, w), .groups = "drop") %>%
    mutate(level = as.character(level))
}
overall <- function(d) tibble(n = fmt_n(nrow(d)), iw = fmt_iw(d$iwisescore, d$w))

style_tab <- function(ft, title, note) {                    # shared table style (Times New Roman 9)
  ft %>%
    set_caption(title) %>%
    align(j = seq(2, ncol_keys(ft)), align = "center", part = "all") %>%
    add_footer_lines(note) %>%
    font(fontname = "Times New Roman", part = "all") %>%
    fontsize(size = 9, part = "all") %>%
    bold(part = "header") %>%
    padding(padding.top = 1, padding.bottom = 1, part = "all") %>%   # tight rows
    line_spacing(space = 1, part = "all") %>%
    autofit() %>%
    fit_to_width(max_width = page_w)
}
note_iw <- "n unweighted; IWISE mean (SD) weighted with population projection weights."

v.tabA <- c("Gender"                 = "female",            # row title = variable
            "Age group"              = "age_gp_profile",
            "Marital status"         = "maritalstatus",
            "Education"              = "education",
            "Employment"             = "employment",
            "Urbanicity"             = "urban_imp",
            "Food and Shelter Index" = "INDEX_FS")

tabA_rows <- bind_rows(lapply(names(v.tabA), function(lab) {
  v <- v.tabA[[lab]]
  body <- full_join(iwise_by(samples$FLI, v), iwise_by(samples$Income, v),
                    by = "level", suffix = c("_fl", "_inc"))
  bind_rows(tibble(level = lab, head = TRUE), body %>% mutate(head = FALSE))
}))

tabA <- bind_rows(
  bind_cols(tibble(level = "Overall", head = TRUE),
            overall(samples$FLI)    %>% rename(n_fl  = n, iw_fl  = iw),
            overall(samples$Income) %>% rename(n_inc = n, iw_inc = iw)),
  tabA_rows) %>%
  mutate(across(c(n_fl, iw_fl, n_inc, iw_inc), ~ replace_na(.x, ""))) %>%
  select(level, n_fl, iw_fl, n_inc, iw_inc, head)

tA_head   <- which(tabA$head)                               # bold rows
tA_levels <- which(!tabA$head)                              # indented rows

ftA <- flextable(select(tabA, -head)) %>%
  set_header_labels(level = "Characteristic",
                    n_fl  = "n", iw_fl  = "IWISE, mean (SD)",
                    n_inc = "n", iw_inc = "IWISE, mean (SD)") %>%
  add_header_row(values = c("", "FLI sample", "Income quintile sample"), colwidths = c(1, 2, 2)) %>%
  bold(i = tA_head, j = 1, part = "body") %>%
  hline(i = 1, part = "body") %>%
  style_tab("Table 3. IWISE score by analytical sample and participant characteristics", note_iw) %>%
  padding(i = tA_levels, j = 1, padding.left = 12, part = "body")   # indent (after style_tab)
# ftA                                                       # preview (opens the viewer)
save_as_docx(ftA, path = "tables/table3_iwise_by_characteristics.docx")

fl_out  <- iwise_by(samples$FLI, "FLI_3item") %>%
  bind_rows(overall(samples$FLI) %>% mutate(level = "Total"))
inc_out <- iwise_by(samples$Income, "INCOME_5") %>%
  mutate(level = recode(level, "1" = "Q1 (poorest)", "2" = "Q2", "3" = "Q3",
                        "4" = "Q4", "5" = "Q5 (richest)")) %>%
  bind_rows(overall(samples$Income) %>% mutate(level = "Total"))
stopifnot(nrow(fl_out) == nrow(inc_out))                    # 5 categories + total each

tabB <- bind_cols(fl_out  %>% select(fl_cat = level, fl_n = n, fl_iw = iw),
                  tibble(gap = ""),
                  inc_out %>% select(inc_cat = level, inc_n = n, inc_iw = iw))

ftB <- flextable(tabB) %>%
  set_header_labels(fl_cat = "Category", fl_n = "n", fl_iw = "IWISE, mean (SD)", gap = "",
                    inc_cat = "Quintile", inc_n = "n", inc_iw = "IWISE, mean (SD)") %>%
  add_header_row(values = c("Financial Life Index", "", "Income quintile"), colwidths = c(3, 1, 3)) %>%
  bold(i = nrow(tabB), part = "body") %>%
  hline(i = nrow(tabB) - 1, part = "body") %>%
  style_tab("Table B. IWISE score by outcome category", note_iw) %>%
  align(j = c(1, 5), align = "left", part = "all") %>%
  width(j = 4, width = 0.2)
# ftB                                                       # preview (opens the viewer)
save_as_docx(ftB, path = "tables/tableB_iwise_by_outcome.docx")


# ---- 7. MODEL TABLES ----------------------------------------------------------
fits <- readRDS("models_final.rds")                         # m.fl.0, m.fl.1, m.inc.0, m.inc.1
minus <- function(x) gsub("-", "\u2212", x)                 # proper minus sign

# 7a. Table 4 (thesis): association between IWISE score and the outcomes
or_row <- function(m, label) {
  cf <- coef(summary(m))["iwisescore", ]
  b  <- cf["Estimate"]; se <- cf["Std. Error"]; p <- cf["Pr(>|z|)"]
  lo <- b - 1.96 * se;  hi <- b + 1.96 * se                 # 95% Wald CI
  tibble(model = label,
         beta  = minus(sprintf("%.3f (%.3f, %.3f)", b, lo, hi)),
         or1   = sprintf("%.3f (%.3f, %.3f)", exp(b), exp(lo), exp(hi)),
         or12  = sprintf("%.3f (%.3f, %.3f)", exp(12 * b), exp(12 * lo), exp(12 * hi)),
         p     = ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))
}
empty <- function(label) tibble(model = label, beta = "", or1 = "", or12 = "", p = "")

tab4 <- bind_rows(empty("Financial Life Index"),
                  or_row(fits$m.fl.0,  "Unadjusted"),
                  or_row(fits$m.fl.1,  "Adjusted"),
                  empty("Income quintile"),
                  or_row(fits$m.inc.0, "Unadjusted"),
                  or_row(fits$m.inc.1, "Adjusted"))
t4_head   <- c(1, 4)                                        # outcome title rows
t4_models <- c(2, 3, 5, 6)

ft4 <- flextable(tab4) %>%
  set_header_labels(model = "Outcome / model", or1 = "OR per 1 point (95% CI)",
                    or12 = "OR per 12 points (95% CI)", p = "p") %>%
  compose(part = "header", j = "beta", value = as_paragraph("\u03b2", as_sub("1"), " (95% CI)")) %>%
  compose(part = "header", j = "p", value = as_paragraph(as_i("p"))) %>%
  compose(i = 3, j = 1, value = as_paragraph("Adjusted", as_sup("a"))) %>%
  compose(i = 5, j = 1, value = as_paragraph("Unadjusted", as_sup("b"))) %>%
  compose(i = 6, j = 1, value = as_paragraph("Adjusted", as_sup("a"))) %>%
  bold(i = t4_head, j = 1, part = "body") %>%
  italic(i = t4_head, j = 1, part = "body") %>%
  bold(i = t4_models, j = "or12", part = "body") %>%
  add_footer_lines(c("a", "b", "")) %>%
  compose(part = "footer", i = 1, j = 1, value = as_paragraph(as_sup("a"),
    " Adjusted for gender, age, marital status, education, employment status, household size, ",
    "urbanicity, Food and Shelter Index, GDP per capita, DALYs of enteric disease and progress ",
    "towards SDG 6.1.")) %>%
  compose(part = "footer", i = 2, j = 1, value = as_paragraph(as_sup("b"),
    " Random intercept only (no random IWISE slope).")) %>%
  compose(part = "footer", i = 3, j = 1, value = as_paragraph(
    "\u03b2", as_sub("1"), " = coefficient of the IWISE score; OR = odds ratio = exp(\u03b2",
    as_sub("1"), "); OR per 12 points = exp(12 \u00d7 \u03b2", as_sub("1"),
    "). An OR below 1 indicates lower odds of a higher outcome category with greater water insecurity.")) %>%
  set_caption("Table 4. Association between IWISE score and financial outcomes") %>%
  align(j = 2:5, align = "center", part = "all") %>%
  font(fontname = "Times New Roman", part = "all") %>%
  fontsize(size = 9, part = "all") %>%
  bold(part = "header") %>%
  padding(padding.top = 1, padding.bottom = 1, part = "all") %>%
  line_spacing(space = 1, part = "all") %>%
  autofit() %>%
  fit_to_width(max_width = page_w) %>%
  padding(i = t4_models, j = 1, padding.left = 12, part = "body")   # indent the models
ft4                                                       # preview (opens the viewer)

save_as_docx(ft4, path = "tables/table4_iwise_outcomes.docx")

# 7b. Table 5 (thesis): country-level covariates, adjusted FLI model
m_ctx <- fits$m.fl.1
ctx_terms <- c("GDP per capita (log)"     = "log_gdp_c",
               "Progress towards SDG 6.1" = "bas_rate_pp",
               "Enteric disease DALYs"    = "daly_enteric_model_c")
cf_ctx <- coef(summary(m_ctx))
stopifnot(all(ctx_terms %in% rownames(cf_ctx)))

tab5 <- tibble(covariate = names(ctx_terms),
               b  = cf_ctx[ctx_terms, "Estimate"],
               se = cf_ctx[ctx_terms, "Std. Error"],
               p  = cf_ctx[ctx_terms, "Pr(>|z|)"]) %>%
  mutate(or = sprintf("%.3f (%.3f\u2013%.3f)", exp(b), exp(b - 1.96 * se), exp(b + 1.96 * se)),
         p  = ifelse(p < 0.001, "<0.001", sprintf("%.3f", p))) %>%
  select(covariate, or, p)

ft5 <- flextable(tab5) %>%
  set_header_labels(covariate = "Covariate (centred)", or = "OR (95% CI)", p = "p") %>%
  compose(part = "header", j = "p", value = as_paragraph(as_i("p"))) %>%
  add_footer_lines(paste("OR = odds ratio per one-unit increase, from the adjusted",
                         "Financial Life Index model; 95% Wald confidence intervals.")) %>%
  set_caption("Table 5. Associations of country-level covariates with the Financial Life Index") %>%
  align(j = 2:3, align = "center", part = "all") %>%
  font(fontname = "Times New Roman", part = "all") %>%
  fontsize(size = 9, part = "all") %>%
  bold(part = "header") %>%
  padding(padding.top = 1, padding.bottom = 1, part = "all") %>%
  line_spacing(space = 1, part = "all") %>%
  autofit() %>%
  fit_to_width(max_width = page_w)
ft5
save_as_docx(ft5, path = "tables/table5_country_covariates.docx")

# 7c. Country ORs by World Bank income group (numbers for Results 3.4)
by_cy <- read.csv("iwise_by_country.csv")                   # country ORs saved by 08.2

grp_inc <- bind_rows(FLI    = distinct(samples$FLI,    country_year, country_income_group),
                     Income = distinct(samples$Income, country_year, country_income_group),
                     .id = "outcome") %>%
  mutate(country_year = as.character(country_year))

by_cy %>%
  mutate(country_year = as.character(country_year)) %>%
  left_join(grp_inc, by = c("outcome", "country_year")) %>%
  group_by(outcome, country_income_group) %>%
  summarise(n         = n(),                                # countries
            median_OR = median(OR),
            min_OR    = min(OR),
            max_OR    = max(OR),
            range     = max(OR) - min(OR),                  # check "greatest variation"
            n_above_1 = sum(OR > 1),
            lowest    = label[which.min(OR)],               # country with the lowest OR
            highest   = label[which.max(OR)],               # country with the highest OR
            .groups = "drop") %>%
  mutate(across(median_OR:range, ~ round(.x, 3))) %>%
  print(n = Inf)


# ---- 8. UNFINISHED: MISSING IWISE ITEMS ---------------------------------------
# Placeholder from your script: fill in the 12 item column names first.
# iwise_items <- d.iwise[, c("...")]                        # your 12 IWISE item columns
# n_miss <- rowSums(is.na(iwise_items))
# table(n_miss, is.na(d.iwise$iwisescore))