# Descriptive analysis

# income quintiles: income_5
# %% Install packages
install.packages("ggplot2")
library(ggplot2)
install.packages(c("jsonlite", "curl", "sysfonts", "showtextdb", "showtext"))
install.packages("showtext")
library(showtext)

font_add_google("Source Serif 4", "source_serif")
showtext_auto()


# %% Set working directory and load data
setwd("Q:/Abteilungsprojekte/Sandec/7_PHIC/02-Projects/P07-GLO-IWISE/P07-03-Analysis")
d.iwise <- read.csv("IWISE_all.csv", header = TRUE, sep = ",")
summary(d.iwise)


# ---- HISTOGRAMS: IWISE, FLI, INCOME QUINTILES --------------------------------
# install.packages("MetBrewer")
library(tidyverse)
library(patchwork)
library(MetBrewer)

pal     <- MetBrewer::MetPalettes$Archambault[[1]]          # full palette, for reference
col_cat <- c("#ab3329", "#ed968c", "#f9d14a", "#88a0dc", "#381a61")   # 5 categories, as in Figure 1
col_iw  <- "#381a61"                                        # IWISE bars: dark purple
font    <- "Times New Roman"

# Larger text for figures that stand alone
theme_hist <- theme_minimal(base_size = 14, base_family = font) +
  theme(panel.grid         = element_blank(),
        panel.grid.major.y = element_line(colour = "grey90", linewidth = 0.3),
        axis.line.x        = element_line(colour = "black"),
        axis.ticks.x       = element_line(colour = "black"),
        axis.text          = element_text(colour = "black", size = 12),
        axis.title         = element_text(colour = "black", size = 13),
        plot.title         = element_text(colour = "black", face = "bold", size = 15, hjust = 0.5),
        plot.title.position = "plot")                       # centre over the whole figure, not just the panel

y_counts <- scale_y_continuous(labels = scales::label_comma(),
                               expand = expansion(mult = c(0, 0.05)))

# Saving: sharp PNG; if showtext is active, its text resolution is matched to the image
save_fig <- function(file, plot, width, height) {
  if ("showtext" %in% loadedNamespaces()) {
    showtext::showtext_opts(dpi = 600)
    on.exit(showtext::showtext_opts(dpi = 96))
  }
  ggsave(file, plot, width = width, height = height, dpi = 600,
         bg = "white", device = ragg::agg_png)
}

# 1. IWISE score
p_iw <- ggplot(samples$Income, aes(iwisescore)) +
  geom_histogram(binwidth = 1, boundary = -0.5, fill = col_iw,
                 colour = "white", linewidth = 0.2) +
    geom_vline(xintercept = 12, linetype = "dashed", colour = "grey30", linewidth = 0.6) +   # cut-off at 12 +
  scale_x_continuous(breaks = seq(0, 36, 6), expand = c(0.01, 0)) +
  y_counts +
  labs(title = "IWISE score", x = "IWISE score (0–36)", y = "Number of respondents") +
  theme_hist

# 2. Financial Life Index categories
p_fl <- ggplot(samples$FLI, aes(factor(FLI_3item), fill = factor(FLI_3item))) +
  geom_bar(width = 0.75) +
  scale_fill_manual(values = col_cat, guide = "none") +
  y_counts +
  labs(title = "Financial Life Index", x = "Category", y = "Number of respondents") +
  theme_hist

# 3. Income quintiles
p_inc <- ggplot(samples$Income, aes(factor(INCOME_5), fill = factor(INCOME_5))) +
  geom_bar(width = 0.75) +
  scale_fill_manual(values = col_cat, guide = "none") +
  scale_x_discrete(labels = paste0("Q", 1:5)) +
  y_counts +
  labs(title = "Income quintile", x = "Quintile", y = "Number of respondents") +
  theme_hist

# Separate figures
save_fig("figures/hist_iwise.png",  p_iw,  width = 7, height = 4)
save_fig("figures/hist_fli.png",    p_fl,  width = 6, height = 4)
save_fig("figures/hist_income.png", p_inc, width = 6, height = 4)

# Stacked on top of each other
p_stack <-  p_iw / p_fl / p_inc
save_fig("figures/hist_stacked.png", p_stack, width = 7, height = 11)
#%% Country overview

#country income group
str(d.iwise$country_income_group)
summary(d.iwise$country_income_group)
sort(unique(d.iwise$country_income_group))
sum(is.na(d.iwise$country_income_level))


lvls <- c("", "Low income", "Lower middle income",
          "Upper middle income", "High income")

d.iwise$country_income_group <- factor(d.iwise$country_income_group,
                                       levels = lvls,
                                       labels = c("Not classified", "Low income",
                                                  "Lower middle income",
                                                  "Upper middle income", "High income"),
                                       ordered = TRUE)

table(d.iwise$country_income_group, useNA = "ifany")

str(d.iwise$country_income_group)
sum(is.na(d.iwise$country_income_level))

country_lvl <- unique(d.iwise[, c("countrynew", "country_income_group")])
country_lvl <- country_lvl[country_lvl$country_income_group != "Not classified" |
                           is.na(country_lvl$country_income_group), ]
country_lvl <- droplevels(country_lvl)

levels(country_lvl$country_income_group)

ggplot(country_lvl, aes(x = country_income_group)) +
  geom_bar(fill = "#3F4624", color = "white") +
  geom_text(stat = "count", aes(label = after_stat(count)), vjust = -0.5, size = 3.5) +
  labs(title = "Number of Countries by Income Group",
       x = "Income Group", y = "Number of Countries") +
  theme(plot.title = element_text(hjust = 0.5),
        axis.text.x = element_text(angle = 30, hjust = 1),
        axis.text = element_text(size = 24),
        axis.title = element_text(size = 28))

ggsave("distribution_countries_income.png", width = 8, height = 5, dpi = 300, scale = 0.7)



class(country_lvl$country_income_group)
levels(country_lvl$country_income_group)





iwise_items <- d.iwise[, paste0("WP", ...)]   # your 12 item columns
n_miss <- rowSums(is.na(iwise_items))
table(n_miss, is.na(d.iwise$iwise_score))




# ============================================================================
# Exclusion flow for the sample description (Results 3.1)
# Counts each exclusion step in order: a respondent is counted only at the
# FIRST step that removes them, so the steps add up to the final N.
# Needs: d.iwise (all respondents), v.model.fl, v.model.inc (from 05 script)
# ============================================================================

library(dplyr)

# Variable names in the model lists must exist in d.iwise; if this stops,
# swap in the uncentred names (e.g. hhsize instead of hhsize_c)
stopifnot(all(v.model.fl  %in% names(d.iwise)),
          all(v.model.inc %in% names(d.iwise)))

# ---- 1. Full dataset --------------------------------------------------------
d.iwise %>% summarise(n = n(),
                      countries = n_distinct(country_name),
                      country_years = n_distinct(country_year))

# Check that country_year 19 is Palestine 2025 (from earlier output)
d.iwise %>% filter(country_year == 19) %>% count(country_name)

# ---- 2. Flow function -------------------------------------------------------
flow <- function(data, steps) {
  keep <- rep(TRUE, nrow(data))
  out  <- tibble(step = "Full dataset", n_excluded = NA_integer_,
                 n_remaining = nrow(data),
                 countries   = n_distinct(data$country_name))
  for (s in names(steps)) {
    drop <- keep & steps[[s]]                 # newly excluded at this step
    keep <- keep & !steps[[s]]
    out  <- add_row(out, step = s, n_excluded = sum(drop),
                    n_remaining = sum(keep),
                    countries   = n_distinct(data$country_name[keep]))
  }
  list(table = out, keep = keep)
}

# ---- 3. Shared exclusions ---------------------------------------------------
shared <- with(d.iwise, list(
  "Palestine 2025 (no weights)" = country_year %in% 19,
  "Venezuela (no GDP)"          = country_name %in% "Venezuela, RB",
  "Argentina (outdated JMP)"    = country_name %in% "Argentina",
  "Missing IWISE item(s)"       = is.na(iwisescore)
))

# ---- 4. FLI sample ----------------------------------------------------------
fl <- flow(d.iwise, c(shared, with(d.iwise, list(
  "Egypt (FLI not fielded)"          = country_name %in% "Egypt, Arab Rep.",
  "Morocco (FLI not fielded)"        = country_name %in% "Morocco",
  "Missing FLI"                      = is.na(FLI_3item)
)), list(
  "Missing covariates" = !complete.cases(select(d.iwise, all_of(v.model.fl)))
)))
fl$table

# ---- 5. Income sample -------------------------------------------------------
inc <- flow(d.iwise, c(shared, with(d.iwise, list(
  "Zimbabwe (no income quintiles)" = country_name %in% "Zimbabwe",
  "Missing income quintile"        = is.na(INCOME_5)
)), list(
  "Missing covariates" = !complete.cases(select(d.iwise, all_of(v.model.inc)))
)))
inc$table

# ---- 6. Raw country sizes (for the text) ------------------------------------
d.iwise %>%
  filter(country_name %in% c("Argentina", "Venezuela, RB", "Zimbabwe",
                             "Egypt, Arab Rep.", "Morocco", "India") |
         country_year %in% 19) %>%
  count(country_name, country_year)

# ---- 7. India: FLI loss -----------------------------------------------------
d.iwise %>%
  filter(country_name == "India", !is.na(iwisescore)) %>%
  summarise(n = n(),
            missing_fli = sum(is.na(FLI_3item)),
            pct_missing = round(100 * mean(is.na(FLI_3item)), 1))

# ---- 8. Check against the model samples -------------------------------------
# Should match 73,109 / 72 and 83,075 / 73 (or your current numbers)
c(fli = sum(fl$keep), income = sum(inc$keep))
c(fli = sum(d.fl$cc), income = sum(d.inc$cc))

# ---- 9. IWISE: kept vs dropped (respondents with an IWISE score) -----------
iwise_gap <- function(keep) {
  d.iwise %>%
    mutate(kept = keep) %>%
    filter(!is.na(iwisescore)) %>%
    group_by(kept) %>%
    summarise(n = n(), mean_iwise = round(mean(iwisescore), 2), .groups = "drop")
}
iwise_gap(fl$keep)
iwise_gap(inc$keep)



# ============================================================================
# DESCRIPTIVE ANALYSIS (Results 3.1-3.2)
# All percentages, means and SDs are weighted with the population projection
# weights (projectionwgt_svy_yr), as the READ_ME requires for descriptives.
# Ns are unweighted.
# Needs: data/iwise_data_prepared.rds (from 05)
# Packages: tidyverse, survey, gtsummary, wCorr
# ============================================================================
install.packages("gtsummary")
install.packages("wCorr")
install.packages("survey")   # only if it isn't installed yet
library(survey)
library(tidyverse)
library(survey)       # survey design object for the weighted Table 1
library(gtsummary)    # Table 1
library(wCorr)        # weighted Spearman correlation

list2env(readRDS("data/iwise_data_prepared.rds"), envir = globalenv())
dir.create("tables", showWarnings = FALSE)

v.pw <- "projectionwgt_svy_yr"                              # projection weight (descriptives only)

# Analytic samples = the model samples (complete cases from 05)
d.fl.s  <- d.fl  %>% filter(cc)
d.inc.s <- d.inc %>% filter(cc)
samples <- list(FLI = d.fl.s, Income = d.inc.s)

stopifnot(v.pw %in% names(d.fl.s), v.pw %in% names(d.inc.s))   # weight must be in the frames
sapply(samples, function(d) c(n = nrow(d), na_weight = sum(is.na(d[[v.pw]]))))   # na_weight should be 0
c(fli = nrow(d.fl.s), income = nrow(d.inc.s))               # should be 73,109 and 83,075


# ---- 0. HELPERS -------------------------------------------------------------
wmean <- function(x, w) sum(w * x) / sum(w)
wsd   <- function(x, w) sqrt(sum(w * (x - wmean(x, w))^2) / sum(w))
wquant <- function(x, w, p) {                               # weighted quantile (e.g. median: p = 0.5)
  o <- order(x); cw <- cumsum(w[o]) / sum(w)
  x[o][which(cw >= p)[1]]
}

# IWISE categories from the NON-imputed score (WIcat4 uses the imputed score).
# Cut-offs: Young et al. (2023), BMJ Global Health. Check against your methods.
iwise_cat <- function(x) cut(x, breaks = c(-Inf, 2, 11, 23, Inf),
                             labels = c("No-to-marginal (0-2)", "Low (3-11)",
                                        "Moderate (12-23)", "High (24-36)"))

samples <- lapply(samples, function(d) d %>%
  mutate(w         = .data[[v.pw]],
         iwise_cat = iwise_cat(iwisescore),
         iwise12   = iwisescore >= 12))


# ---- 1. TABLE 1: SAMPLE CHARACTERISTICS BY WATER INSECURITY -----------------
# Weighted % (unweighted n) per IWISE category, plus an overall column.
# Change v.tab1 if a name differs in your data (e.g. hhsize).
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
t1.inc


install.packages(c("flextable", "officer"))   # only once

library(flextable)

save_docx <- function(tbl, file, title) {
  as_flex_table(tbl) %>%                                    # gtsummary -> Word table
    set_caption(title) %>%
    font(fontname = "Times New Roman", part = "all") %>%    # same font as your figures
    fontsize(size = 9, part = "all") %>%
    autofit() %>%
    save_as_docx(path = file)
}

save_docx(t1.fl,  "tables/table1_fli.docx",    "Table 1a. Sample characteristics, Financial Life Index sample")
save_docx(t1.inc, "tables/table1_income.docx", "Table 1b. Sample characteristics, income quintile sample")


# Export: CSV, and LaTeX for Overleaf (needs \usepackage{booktabs})
write.csv(as_tibble(t1.fl),  "tables/table1_fli.csv",    row.names = FALSE)
write.csv(as_tibble(t1.inc), "tables/table1_income.csv", row.names = FALSE)
writeLines(as_kable(t1.fl,  format = "latex", booktabs = TRUE), "tables/table1_fli.tex")
writeLines(as_kable(t1.inc, format = "latex", booktabs = TRUE), "tables/table1_income.tex")


# ---- 2. IWISE DISTRIBUTION ---------------------------------------------------
iwise_summary <- function(d) {
  d %>% summarise(n         = n(),                                   # unweighted
                  mean      = wmean(iwisescore, w),
                  sd        = wsd(iwisescore, w),
                  median    = wquant(iwisescore, w, 0.5),
                  p25       = wquant(iwisescore, w, 0.25),
                  p75       = wquant(iwisescore, w, 0.75),
                  pct_ge12  = 100 * wmean(iwise12, w),                # moderate-to-high
                  .groups   = "drop")
}

# 2a. Overall, per sample
bind_rows(lapply(samples, iwise_summary), .id = "sample") %>%
  mutate(across(where(is.double), ~ round(.x, 2)))

# 2b. Four categories, per sample
bind_rows(lapply(samples, function(d) d %>%
  group_by(iwise_cat) %>%
  summarise(n = n(), w = sum(w), .groups = "drop") %>%
  mutate(pct = round(100 * w / sum(w), 1)) %>% select(-w)), .id = "sample")

# 2c. By World Bank income group (if the variable exists)
if ("country_income_group" %in% names(samples$FLI)) {
  samples$FLI %>% group_by(country_income_group) %>% iwise_summary() %>%
    mutate(across(where(is.double), ~ round(.x, 2))) %>% print()
}


# ---- 3. OUTCOME DISTRIBUTIONS ------------------------------------------------
wtab <- function(d, var) {                                  # weighted % per category
  d %>% group_by(category = .data[[var]]) %>%
    summarise(n = n(), w = sum(w), .groups = "drop") %>%
    mutate(pct = round(100 * w / sum(w), 1)) %>% select(-w)
}
wtab(samples$FLI,    "FLI_3item")
wtab(samples$Income, "INCOME_5")                            # not exactly 20% each after weighting


# ---- 4. OUTCOMES BY WATER INSECURITY CATEGORY (unadjusted) -------------------
# Row %: distribution of the outcome within each IWISE category.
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


# ---- 5. CORRELATION BETWEEN THE TWO OUTCOMES ---------------------------------
# Respondents in the FLI sample who also have an income quintile.
d.both <- samples$FLI %>% filter(!is.na(INCOME_5))
nrow(d.both)
weightedCorr(as.integer(factor(d.both$FLI_3item)),          # ranks only, so category codes are fine
             as.integer(factor(d.both$INCOME_5)),
             method = "Spearman", weights = d.both$w)


# ---- 6. COUNTRY-YEAR TABLE (appendix) ----------------------------------------
# One row per country-year: n, weighted IWISE, % moderate-to-high, country-level covariates.
# DALYs vary by age and sex within a country-year, so they are averaged with the weights.
# Uses the UNCENTRED covariates; adjust the names if yours differ.
v.ctx.desc <- c("gdp_pc_ppp", "bas_rate_pp", "daly_enteric_model")

cy_in <- union(samples$FLI$country_year, samples$Income$country_year)   # country-years in either sample

cy_table <- d.iwise %>%
  filter(country_year %in% cy_in, !is.na(iwisescore)) %>%   # respondents with an IWISE score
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
# Includes all 74 country-years (Egypt and Morocco: FLI only; Zimbabwe: income only).
# n here = respondents with an IWISE score, before covariate exclusions.

# Summary across country-years (for the text)
cy_table %>% summarise(across(c(iwise, pct_ge12, any_of(v.ctx.desc)),
                              list(median = median, min = min, max = max)))





# ---- 7. IWISE DISTRIBUTION BY INCOME GROUP (table for Word) -----------------
library(flextable)

inc_lev <- c("Low income", "Lower middle income", "Upper middle income", "High income")
table(samples$FLI$country_income_group, useNA = "ifany")   # check: labels must match inc_lev, no NA

pct_cat <- function(cat, w, l) sprintf("%.1f", 100 * wmean(cat == l, w))   # weighted % in category l

iwise_row <- function(d) {
  d %>% summarise(
    n                      = n(),                                         # unweighted
    `Country-years`        = n_distinct(country_year),
    `Mean (SD)`            = sprintf("%.1f (%.1f)", wmean(iwisescore, w), wsd(iwisescore, w)),
    `Median (IQR)`         = sprintf("%g (%g–%g)", wquant(iwisescore, w, 0.5),
                                     wquant(iwisescore, w, 0.25), wquant(iwisescore, w, 0.75)),
    `Score ≥12 (%)`        = sprintf("%.1f", 100 * wmean(iwise12, w)),   # moderate-to-high
    `No-to-marginal (%)`   = pct_cat(iwise_cat, w, levels(iwise_cat)[1]),
    `Low (%)`              = pct_cat(iwise_cat, w, levels(iwise_cat)[2]),
    `Moderate (%)`         = pct_cat(iwise_cat, w, levels(iwise_cat)[3]),
    `High (%)`             = pct_cat(iwise_cat, w, levels(iwise_cat)[4]),
    .groups = "drop")
}

iwise_table <- function(d) {
  d <- d %>% mutate(`Income group` = factor(country_income_group, levels = inc_lev))
  bind_rows(iwise_row(d) %>% mutate(`Income group` = "All"),           # overall row first
            d %>% group_by(`Income group`) %>% iwise_row() %>%
              mutate(`Income group` = as.character(`Income group`))) %>%
    relocate(`Income group`)
}

it.fl  <- iwise_table(samples$FLI);    it.fl
it.inc <- iwise_table(samples$Income); it.inc
write.csv(it.fl,  "tables/iwise_by_income_group_fli.csv",    row.names = FALSE)
write.csv(it.inc, "tables/iwise_by_income_group_income.csv", row.names = FALSE)

save_iwise_docx <- function(tab, file, title) {
  flextable(tab) %>%
    set_caption(title) %>%
    bold(i = 1, part = "body") %>%                          # "All" row in bold
    hline(i = 1, part = "body") %>%                         # line under the "All" row
    font(fontname = "Times New Roman", part = "all") %>%
    fontsize(size = 9, part = "all") %>%
    add_footer_lines(paste("Percentages, means, SDs, medians and IQRs weighted with population",
                           "projection weights; n unweighted. IWISE categories: no-to-marginal 0–2,",
                           "low 3–11, moderate 12–23, high 24–36.")) %>%
    autofit() %>%
    save_as_docx(path = file)
}

save_iwise_docx(it.fl,  "tables/iwise_by_income_group_fli.docx",
                "Table 2a. IWISE score distribution by World Bank income group, Financial Life Index sample")
save_iwise_docx(it.inc, "tables/iwise_by_income_group_income.docx",
                "Table 2b. IWISE score distribution by World Bank income group, income quintile sample")




# ------ Final table trial --------
# ============================================================================
# TABLES A AND B: IWISE SCORE BY CHARACTERISTICS AND BY OUTCOME CATEGORY
# n unweighted; IWISE mean (SD) weighted with population projection weights.
# Needs the setup of descriptives.R (samples, wmean, wsd); run that first.
# ============================================================================

library(tidyverse)
library(flextable)

stopifnot(exists("samples"), exists("wmean"), exists("wsd"))

fmt_n  <- function(n) format(n, big.mark = ",")
fmt_iw <- function(x, w) sprintf("%.1f (%.1f)", wmean(x, w), wsd(x, w))

# n and weighted IWISE mean (SD) per level of one variable
iwise_by <- function(d, var) {
  d %>%
    group_by(level = factor(.data[[var]])) %>%               # keeps the factor (or numeric) order
    summarise(n = fmt_n(n()), iw = fmt_iw(iwisescore, w), .groups = "drop") %>%
    mutate(level = as.character(level))
}

overall <- function(d) tibble(n = fmt_n(nrow(d)), iw = fmt_iw(d$iwisescore, d$w))

# Shared table style (Times New Roman 9, like Table 1)
style_tab <- function(ft, title, note) {
  ft %>%
    set_caption(title) %>%
    align(j = seq(2, ncol_keys(ft)), align = "center", part = "all") %>%   # numbers centred, labels left
    add_footer_lines(note) %>%
    font(fontname = "Times New Roman", part = "all") %>%
    fontsize(size = 9, part = "all") %>%
    bold(part = "header") %>%
    padding(padding.top = 1, padding.bottom = 1, part = "all") %>%   # tighter rows (default is 5 pt)
    line_spacing(space = 1, part = "all") %>%                        # single line spacing
    autofit() %>%
    fit_to_width(max_width = 6.3)                                    # no wider than the text area
}
note <- "n unweighted; IWISE mean (SD) weighted with population projection weights."


# ---- TABLE A: BY PARTICIPANT CHARACTERISTICS --------------------------------
# Names = row titles in the table, values = variable names in the data.
v.tabA <- c("Gender"                 = "female",
            "Age group"              = "age_gp_profile",
            "Marital status"         = "maritalstatus",
            "Education"              = "education",
            "Employment"             = "employment",
            "Urbanicity"             = "urban_imp",
            "Food and Shelter Index" = "INDEX_FS")

tabA_rows <- bind_rows(lapply(names(v.tabA), function(lab) {
  v <- v.tabA[[lab]]
  fl  <- iwise_by(samples$FLI,    v)
  inc <- iwise_by(samples$Income, v)
  body <- full_join(fl, inc, by = "level", suffix = c("_fl", "_inc"))   # same levels in both samples
  bind_rows(tibble(level = lab, head = TRUE),                           # variable title row
            body %>% mutate(head = FALSE))
}))

tabA <- bind_rows(
  bind_cols(tibble(level = "Overall", head = TRUE),
            overall(samples$FLI)    %>% rename(n_fl  = n, iw_fl  = iw),
            overall(samples$Income) %>% rename(n_inc = n, iw_inc = iw)),
  tabA_rows) %>%
  mutate(across(c(n_fl, iw_fl, n_inc, iw_inc), ~ replace_na(.x, ""))) %>%
  select(level, n_fl, iw_fl, n_inc, iw_inc, head)

head_rows <- which(tabA$head)                               # rows to print in bold
level_rows <- which(!tabA$head)                             # rows to indent

ftA <- flextable(select(tabA, -head)) %>%
  set_header_labels(level = "Characteristic",
                    n_fl  = "n", iw_fl  = "IWISE, mean (SD)",
                    n_inc = "n", iw_inc = "IWISE, mean (SD)") %>%
  add_header_row(values = c("", "FLI sample", "Income quintile sample"),
                 colwidths = c(1, 2, 2)) %>%                # two overarching columns
  bold(i = head_rows, j = 1, part = "body") %>%
  padding(i = level_rows, j = 1, padding.left = 12, part = "body") %>%   # indent the levels
  hline(i = 1, part = "body") %>%                           # line under "Overall"
  style_tab("Table A. IWISE score by participant characteristics", note)
ftA   # uncomment to preview (opens the viewer)


# ---- TABLE B: BY OUTCOME CATEGORY -------------------------------------------
fl_out  <- iwise_by(samples$FLI,    "FLI_3item") %>%
  bind_rows(overall(samples$FLI) %>% mutate(level = "Total"))
inc_out <- iwise_by(samples$Income, "INCOME_5") %>%
  mutate(level = recode(level, "1" = "Q1 (poorest)", "2" = "Q2", "3" = "Q3",
                        "4" = "Q4", "5" = "Q5 (richest)")) %>%
  bind_rows(overall(samples$Income) %>% mutate(level = "Total"))
stopifnot(nrow(fl_out) == nrow(inc_out))                    # both have 5 categories + total

tabB <- bind_cols(fl_out  %>% select(fl_cat = level, fl_n = n, fl_iw = iw),
                  tibble(gap = ""),                         # empty column between the outcomes
                  inc_out %>% select(inc_cat = level, inc_n = n, inc_iw = iw))

ftB <- flextable(tabB) %>%
  set_header_labels(fl_cat = "Category", fl_n = "n", fl_iw = "IWISE, mean (SD)",
                    gap = "",
                    inc_cat = "Quintile", inc_n = "n", inc_iw = "IWISE, mean (SD)") %>%
  add_header_row(values = c("Financial Life Index", "", "Income quintile"),
                 colwidths = c(3, 1, 3)) %>%
  bold(i = nrow(tabB), part = "body") %>%                   # "Total" row in bold
  hline(i = nrow(tabB) - 1, part = "body") %>%              # line above "Total"
  style_tab("Table B. IWISE score by outcome category", note) %>%
  align(j = c(1, 5), align = "left", part = "all") %>%      # category labels left
  width(j = 4, width = 0.2)                                 # narrow gap column
ftB   # uncomment to preview (opens the viewer)


# ---- SAVE TO WORD -----------------------------------------------------------
dir.create("tables", showWarnings = FALSE)
save_as_docx(ftA, path = "tables/tableA_iwise_by_characteristics.docx")   # Table A
save_as_docx(ftB, path = "tables/tableB_iwise_by_outcome.docx")           # Table B





# ---- TABLE 3: IWISE AND FINANCIAL OUTCOMES -----------------------------------
library(tidyverse)
library(ordinal)
library(flextable)

fits <- readRDS("models_final.rds")                          # m.fl.0, m.fl.1, m.inc.0, m.inc.1

minus <- function(x) gsub("-", "\u2212", x)                  # proper minus sign

iwise_row <- function(m, label) {
  cf <- coef(summary(m))["iwisescore", ]
  b  <- cf["Estimate"]; se <- cf["Std. Error"]; p <- cf["Pr(>|z|)"]
  lo <- b - 1.96 * se;  hi <- b + 1.96 * se                  # 95% Wald CI
  tibble(model = label,
         beta  = minus(sprintf("%.4f (%.4f, %.4f)", b, lo, hi)),
         or1   = sprintf("%.3f (%.3f, %.3f)", exp(b), exp(lo), exp(hi)),
         or12  = sprintf("%.2f (%.2f, %.2f)", exp(12 * b), exp(12 * lo), exp(12 * hi)),
         p     = ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))
}

empty <- function(label) tibble(model = label, beta = "", or1 = "", or12 = "", p = "")

tab3 <- bind_rows(empty("Financial Life Index"),
                  iwise_row(fits$m.fl.0,  "Unadjusted"),
                  iwise_row(fits$m.fl.1,  "Adjusted"),
                  empty("Income quintile"),
                  iwise_row(fits$m.inc.0, "Unadjusted"),
                  iwise_row(fits$m.inc.1, "Adjusted"))

head_rows  <- c(1, 4)                                        # outcome title rows
model_rows <- c(2, 3, 5, 6)

ft3 <- flextable(tab3) %>%
  set_header_labels(model = "Outcome / model", or1 = "OR per 1 point (95% CI)",
                    or12 = "OR per 12 points (95% CI)", p = "p") %>%
  compose(part = "header", j = "beta",
          value = as_paragraph("\u03b2", as_sub("1"), " (95% CI)")) %>%     # β1 with subscript
  compose(part = "header", j = "p", value = as_paragraph(as_i("p"))) %>%    # italic p
  compose(i = 3, j = 1, value = as_paragraph("Adjusted", as_sup("a"))) %>%  # footnote markers
  compose(i = 5, j = 1, value = as_paragraph("Unadjusted", as_sup("b"))) %>%
  compose(i = 6, j = 1, value = as_paragraph("Adjusted", as_sup("a"))) %>%
  bold(i = head_rows, j = 1, part = "body") %>%
  italic(i = head_rows, j = 1, part = "body") %>%
  bold(i = model_rows, j = "or12", part = "body") %>%       # OR per 12 points in bold, as before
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
  set_caption("Table 3. Association between IWISE score and financial outcomes") %>%
  align(j = 2:5, align = "center", part = "all") %>%
  font(fontname = "Times New Roman", part = "all") %>%
  fontsize(size = 9, part = "all") %>%
  bold(part = "header") %>%
  padding(padding.top = 1, padding.bottom = 1, part = "all") %>%   # small spaces, as in Table A
  line_spacing(space = 1, part = "all") %>%
  autofit() %>%
  fit_to_width(max_width = 6.3) %>%
  padding(i = model_rows, j = 1, padding.left = 12, part = "body") # indent the models

ft3
save_as_docx(ft3, path = "tables/table3_iwise_outcomes.docx")



# ---- TABLE 4: COUNTRY-LEVEL COVARIATES ---------------------------------------
library(tidyverse)
library(ordinal)
library(flextable)

fits  <- readRDS("models_final.rds")
m_ctx <- fits$m.fl.1                                         # CHECK: m.fl.1 (FLI) or m.inc.1 (income)

# Names = labels in the table, values = coefficient names in the model
ctx_terms <- c("GDP per capita (log)"     = "log_gdp_c",
               "Progress towards SDG 6.1" = "bas_rate_pp",
               "Enteric disease DALYs"    = "daly_enteric_model_c")

cf <- coef(summary(m_ctx))
stopifnot(all(ctx_terms %in% rownames(cf)))                  # stops if a name differs

tab4 <- tibble(covariate = names(ctx_terms),
               b  = cf[ctx_terms, "Estimate"],
               se = cf[ctx_terms, "Std. Error"],
               p  = cf[ctx_terms, "Pr(>|z|)"]) %>%
  mutate(or = sprintf("%.2f (%.2f\u2013%.2f)", exp(b), exp(b - 1.96 * se), exp(b + 1.96 * se)),
         p  = ifelse(p < 0.001, "<0.001", sprintf("%.3f", p))) %>%
  select(covariate, or, p)

ft4 <- flextable(tab4) %>%
  set_header_labels(covariate = "Covariate (centred)", or = "OR (95% CI)", p = "p") %>%
  compose(part = "header", j = "p", value = as_paragraph(as_i("p"))) %>%    # italic p
  add_footer_lines(paste("OR = odds ratio per one-unit increase, from the adjusted",
                         "Financial Life Index model; 95% Wald confidence intervals.")) %>%   # CHECK model
  set_caption("Table 4. Association of country-level covariates with the Financial Life Index") %>%
  align(j = 2:3, align = "center", part = "all") %>%
  font(fontname = "Times New Roman", part = "all") %>%
  fontsize(size = 9, part = "all") %>%
  bold(part = "header") %>%
  padding(padding.top = 1, padding.bottom = 1, part = "all") %>%   # small spaces, as in Tables A and 3
  line_spacing(space = 1, part = "all") %>%
  autofit() %>%
  fit_to_width(max_width = 6.3)

save_as_docx(ft4, path = "tables/table4_country_covariates.docx")


table(d.fl$FLI_3item)   # number of people in each FLI category (0, 25, 50, 75, 100)

library(tidyverse)                                             # read.csv, joins, summarise

list2env(readRDS("data/iwise_data_prepared.rds"), envir = globalenv())   # loads d.fl and d.inc
by_cy <- read.csv("iwise_by_country.csv")                      # country-wave ORs saved by 08.2, section 5

grp <- bind_rows(FLI    = distinct(filter(d.fl,  cc), country_year, country_income_group),   # income group per country-wave, FLI sample
                 Income = distinct(filter(d.inc, cc), country_year, country_income_group),   # same for the income sample
                 .id = "outcome") %>%
  mutate(country_year = as.character(country_year))           # same type for the join

by_cy %>%
  mutate(country_year = as.character(country_year)) %>%        # same type for the join
  left_join(grp, by = c("outcome", "country_year")) %>%        # add the income group
  group_by(outcome, country_income_group) %>%                  # per outcome and income group
  summarise(n          = n(),                                  # number of country-waves
            median_OR  = median(OR),                           # median OR (line in the box)
            min_OR     = min(OR),                              # lowest country-wave OR
            max_OR     = max(OR),                              # highest country-wave OR
            n_above_1  = sum(OR > 1),                          # country-waves with OR above 1
            .groups = "drop") %>%
  mutate(across(median_OR:max_OR, ~ round(.x, 3))) %>%         # 3 decimals
  print(n = Inf)                                               # show all rows
