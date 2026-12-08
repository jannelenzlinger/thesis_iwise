# =============================================================================
# 08.2_results_figures.R
# Results and figures from the final (adjusted) models of 08.1
#
#   0  Packages
#   1  Data and final models (models_final.rds)
#   2  Settings: font, colours, theme, helpers
#   3  Figure 1: predicted probabilities at IWISE 0, 12, 24, 36 (reference person)
#   4  Figure 2: 
#   4  Figure 2: IWISE OR overall, with 95% CI and the range across country-years
#   5  Figure 3: IWISE OR for every country-year (all labelled, page width)
#   6  Figure 4: IWISE OR across country income groups
#   7  Figure 5: individual-level covariates, OR with 95% CI
#   8  Check: refit with IWISE in 12-point steps, compare with exp(12 * beta)
#   9  Figure: heatmap FLI x income quintile
#
#   Models: m.fl.1 and m.inc.1 (fully adjusted, random intercept + IWISE slope)
#           for Figures 1-5. All four models for the check in Section 8.
#   Saves:  figures/fig1_pred_probs.png, fig2_iwise_overall.png,
#           fig3_iwise_by_country.png, fig4_iwise_by_income_group.png,
#           fig5_covariates.png, fig_fli_income_heatmap.png,
#           fig_fli_income_heatmap_small.png
#           pred_probs.csv, iwise_by_country.csv, check_iwise12.csv
#           models_iwise12.rds (Section 8, slow: ~2 h per adjusted model)
#   All figures: 600 dpi PNG via ragg (keeps the font, sharp text).
#
#   Run from a fresh R session (Session -> Restart R). Do not install packages
#   in the middle of the script: it can mix package versions in memory.
# =============================================================================


# ---- 0. PACKAGES ------------------------------------------------------------
library(dplyr)                                  # data handling
library(tidyr)                                  # pivot_wider()
library(ggplot2)                                # figures
library(patchwork)                              # combine figures side by side (p1 | p2)
library(ordinal)                                # clmm(), ranef(), condVar()
library(future)                                 # parallel refits
library(furrr)                                  # future_imap()
library(wCorr)                                  # weighted Spearman correlation (heatmap)
# ragg is used through ragg::agg_png (install.packages("ragg") if missing)


# ---- 1. DATA AND MODELS -----------------------------------------------------
list2env(readRDS("data/iwise_data_prepared.rds"), envir = globalenv())   # d.fl, d.inc from 05

# Same analysis samples as 08.1, Section 3 (needed for labels and the refit)
prep <- function(data, y) {
  data %>%
    filter(cc) %>%                                          # 05 complete cases
    mutate(country_year = factor(country_year),             # grouping must be a factor
           across(all_of(y), ~ factor(.x, ordered = TRUE))) # ordered outcome; keeps level order
}
d.fl  <- prep(d.fl,  "FLI_3item")                           # FLI analysis sample
d.inc <- prep(d.inc, "INCOME_5")                            # income-quintile analysis sample

fits <- readRDS("models_final.rds")                         # m.fl.0, m.fl.1, m.inc.0, m.inc.1

# Check: every model loaded, same rows as the data, optimiser message
stopifnot(all(sapply(fits, inherits, "clmm")))              # FALSE = a fit failed in 08.1
stopifnot(nrow(fits$m.fl.1$model)  == nrow(d.fl),
          nrow(fits$m.inc.1$model) == nrow(d.inc))
sapply(fits, function(m) m$optRes$message)                  # "relative convergence" = fine

mods <- list(FLI = fits$m.fl.1, Income = fits$m.inc.1)      # the adjusted models for Figures 1-5


# ---- 2. SETTINGS ------------------------------------------------------------
dir.create("figures", showWarnings = FALSE)                 # output folder

iwise_vals <- c(0, 12, 24, 36)                  # IWISE values for predicted probabilities (12-point steps)
or_unit    <- 1                                 # OR per 1 point (12 = per 12 points)
font       <- "sans"                            # "" = R default

# Reference person: every factor at its reference level and every centred
# covariate at 0 (= sample average). Non-zero values of uncentred covariates
# go here. bas_rate_pp = 0 means no change in SDG 6.1.
# INDEX_FS is NOT centred: 0 = the lowest Food & Shelter score.
# For an average person use: c(INDEX_FS = mean(d.fl$INDEX_FS))
ref_values <- c(INDEX_FS = 0)

# Colours: MetBrewer "Archambault" (MetBrewer::MetPalettes$Archambault[[1]])
col_cat     <- c("#ab3329", "#ed968c", "#f9d14a", "#88a0dc", "#381a61")  # 5 categories, lowest -> highest
col_head    <- "black"                                      # plot titles
col_blue    <- col_cat[4]                                   # light blue of the scheme
blue_tint   <- colorRampPalette(c("white", col_blue))(100)  # lighter versions of the blue
blue_shade  <- colorRampPalette(c(col_blue, "black"))(100)  # darker versions of the blue
col_purple  <- col_cat[5]                                   # dark purple of the scheme
purple_tint <- colorRampPalette(c("white", col_purple))(100)   # lighter versions of the purple
col_stripe  <- "#EEF1FA"                                    # very light blue row stripes

theme_set(theme_minimal(base_size = 12, base_family = font) +
            theme(panel.grid = element_blank(),
                  plot.title = element_text(colour = col_head, face = "bold", size = 14),
                  axis.title = element_text(colour = "grey30", size = 10)))

theme_x_black <- theme(axis.line.x  = element_line(colour = "black"),   # x-axis line
                       axis.ticks.x = element_line(colour = "black"),   # ticks
                       axis.text.x  = element_text(colour = "black"),   # tick labels
                       axis.title.x = element_text(colour = "black"))   # title

pct <- function(x) paste0(round(100 * x), "%")  # 0.153 -> "15%"

or_lab <- function(extra = "") {                # x-axis label that follows or_unit
  paste0(if (or_unit == 1) "IWISE OR per point" else paste("IWISE OR per", or_unit, "points"), extra)
}

# Text colour that is readable on each fill: white or black, whichever has the
# higher contrast with that fill (WCAG relative-luminance formula).
text_on <- function(fill) {
  rgb <- grDevices::col2rgb(fill) / 255                     # hex -> red/green/blue on a 0-1 scale
  lin <- ifelse(rgb <= 0.04045, rgb / 12.92, ((rgb + 0.055) / 1.055)^2.4)   # undo the sRGB gamma
  L   <- colSums(lin * c(0.2126, 0.7152, 0.0722))           # relative luminance
  ifelse(1.05 / (L + 0.05) >= (L + 0.05) / 0.05, "white", "black")   # take the higher contrast
}

# Save every figure the same way: 600 dpi PNG with ragg (sharp, keeps the font).
# width = page_w: the figure fills the text width without Word shrinking it.
page_w <- 6.3                                   # text width of the page in inches (A4, 2.5 cm margins)
save_fig <- function(file, plot, width, height, scale = 1) {
  ggsave(file.path("figures", file), plot, width = width, height = height, scale = scale,
         dpi = 600, bg = "white", device = ragg::agg_png)
}


# ==== SECTIONS 3-8 OF YOUR SCRIPT GO HERE (unchanged) ========================


# ---- 9. FIGURE: HEATMAP FLI x INCOME QUINTILE -------------------------------
# Tile colour = share of each FLI category WITHIN an income quintile
# (weighted with projection weights, as in Tables 1-3; each column sums to 100%).
# Sample: FLI analysis sample (d.fl, complete cases), respondents with an
# income quintile. One hue, light -> dark. Also works at half page width.
d.both <- d.fl %>%
  filter(!is.na(INCOME_5)) %>%                              # FLI sample with an income quintile
  mutate(INCOME_5 = factor(INCOME_5, ordered = TRUE))       # quintile as ordered categories
n_both <- nrow(d.both)
n_both                                                      # check: sample size (goes into the caption)

tab_fi <- d.both %>%
  count(INCOME_5, FLI_3item, wt = projectionwgt_svy_yr) %>%   # weighted count per combination
  group_by(INCOME_5) %>%
  mutate(share = n / sum(n)) %>%                            # share within each quintile
  ungroup()

rho <- weightedCorr(as.integer(d.both$FLI_3item), as.integer(d.both$INCOME_5),
                    method = "Spearman", weights = d.both$projectionwgt_svy_yr)   # weighted rank correlation
rho

# Colours
heat_lo  <- purple_tint[10]                                 # light purple = small share (visible on white)
heat_hi  <- col_purple                                      # dark purple = large share
heat_lim <- c(0, max(tab_fi$share))                         # colour scale from 0 to the largest share
heat_col <- scales::col_numeric(c(heat_lo, heat_hi), domain = heat_lim)   # same mapping as the fill scale
tab_fi   <- mutate(tab_fi, txt_col = text_on(heat_col(share)))            # readable text on each tile

# Plot
p.fi_heat <- ggplot(tab_fi, aes(INCOME_5, FLI_3item, fill = share)) +
  geom_tile(colour = "white", linewidth = 0.8) +            # white gaps between tiles
  geom_text(aes(label = pct(share), colour = txt_col), size = 3.4, family = font) +
  scale_fill_gradient(low = heat_lo, high = heat_hi, limits = heat_lim,
                      labels = pct, name = "Share within quintile") +
  scale_colour_identity() +                                 # use the colours in txt_col as they are
  scale_x_discrete(labels = function(x) paste0("Q", seq_along(x)), expand = c(0, 0)) +   # Q1 ... Q5
  scale_y_discrete(expand = c(0, 0)) +
  labs(x = "Income quintile", y = "Financial Life Index",
       caption = sprintf(paste0("Q1 = poorest, Q5 = richest; each column sums to 100%%.\n",
                                "Weighted with projection weights; n = %s. Spearman's rho = %.2f"),
                         format(n_both, big.mark = ","), rho)) +
  coord_fixed() +                                           # square tiles at any size
  theme_minimal(base_family = font) +
  theme(panel.grid        = element_blank(),
        axis.text         = element_text(size = 11, colour = "black"),
        axis.title        = element_text(size = 11, colour = "black"),
        plot.caption      = element_text(hjust = 0.5, face = "italic", size = 10),
        legend.position   = "bottom",                       # below: keeps the figure narrow
        legend.title      = element_text(size = 10, vjust = 0.8),
        legend.text       = element_text(size = 9),
        legend.key.width  = unit(1.2, "cm"),                # wide, short colour bar
        legend.key.height = unit(0.3, "cm"))
p.fi_heat

save_fig("fig_fli_income_heatmap.png",       p.fi_heat, width = page_w,     height = 4.2, scale = 1.4)   # full page width
save_fig("fig_fli_income_heatmap_small.png", p.fi_heat, width = page_w / 2, height = 3.6, scale = 1.4)   # half page width



# ---- 3. FIGURE 1: PREDICTED PROBABILITIES (12-POINT STEPS) ------------------
# clmm: logit P(Y <= j) = theta_j - eta, with eta = beta_IWISE * IWISE
# + beta * (reference values). Random effects = 0 (a typical country-year).
# P(Y = j) = P(Y <= j) - P(Y <= j-1).
# x and per: only for the refit in Section 8 (iwise12 = IWISE / 12).
pred_ref <- function(m, iwise = iwise_vals, ref = ref_values, x = "iwisescore", per = 1) {
  y   <- all.vars(formula(m))[1]                            # outcome name (first variable in the formula)
  lev <- levels(m$model[[y]])                               # outcome categories, lowest to highest
  ref <- ref[names(ref) %in% names(m$beta)]                 # keep only covariates the model has
  eta_ref <- sum(m$beta[names(ref)] * ref)                  # their contribution to eta
  bind_rows(lapply(iwise, function(v) {                     # repeat for every IWISE value
    cum <- plogis(m$alpha - (m$beta[x] * v / per + eta_ref))   # P(Y <= j), one per threshold
    tibble(iwise = v, category = factor(lev, levels = lev), # one row per category
           prob = diff(c(0, cum, 1)))                       # P(Y = j); sums to 1
  }))
}

pp <- bind_rows(lapply(mods, pred_ref), .id = "outcome")   # predictions for both models

for (o in names(mods)) {                                    # one table per outcome, in %
  pp %>% filter(outcome == o) %>%
    mutate(prob = round(100 * prob, 1)) %>%
    pivot_wider(names_from = category, values_from = prob) %>%   # one row per IWISE value
    print()
}
write.csv(pp, "pred_probs.csv", row.names = FALSE)          # save all predictions

text_on(col_cat)                                            # check: one text colour per category

plot_probs <- function(outcome, title, legend_labels, first_lab, last_lab) {
  d <- filter(pp, outcome == !!outcome) %>%                 # rows of this outcome
    mutate(category = factor(category, levels = unique(category)))  # back to a factor (bind_rows() made it text)
  lo <- d$prob[as.integer(d$category) == 1]                         # lowest category, per IWISE value
  hi <- d$prob[as.integer(d$category) == nlevels(d$category)]       # highest category, per IWISE value
  n  <- length(iwise_vals)                                          # first = lowest, last = highest IWISE
  cap <- paste0(first_lab, ": ", pct(lo[1]), " at IWISE ", iwise_vals[1],
                " → ", pct(lo[n]), " at IWISE ", iwise_vals[n], "\n",
                last_lab,  ": ", pct(hi[1]), " at IWISE ", iwise_vals[1],
                " → ", pct(hi[n]), " at IWISE ", iwise_vals[n])     # caption: change from lowest to highest IWISE
  ggplot(d, aes(prob, factor(iwise, levels = rev(iwise_vals)), fill = category)) +   # first IWISE value on top
    geom_col(width = 0.75, colour = "white", linewidth = 0.4,      # thin white gaps between segments
             position = position_stack(reverse = TRUE)) +   # lowest category on the left
    geom_text(aes(label = ifelse(prob >= 0.045, pct(prob), "")),  # no label on segments under 4.5%
              position = position_stack(vjust = 0.5, reverse = TRUE),
              size = 3.4, family = font,
              colour = text_on(col_cat)[as.integer(d$category)]) +   # readable text on each fill
    scale_fill_manual(values = col_cat, labels = legend_labels) +
    scale_x_continuous(expand = c(0, 0)) +                  # bars fill the panel
    scale_y_discrete(labels = function(x) paste("IWISE", x)) +
    labs(title = title, x = NULL, y = NULL, fill = NULL, caption = cap) +
    theme(legend.position = "top", legend.justification = "left",
          axis.text.x = element_blank(), axis.text.y = element_text(size = 11),
          plot.caption = element_text(hjust = 0.5, face = "italic", size = 10)) +
    guides(fill = guide_legend(nrow = 1, keywidth = 0.6, keyheight = 0.6))
}

# Figure 1, stacked version: FLI on top, income quintile below
p1_stacked <- plot_probs("FLI",    "Financial Life Index category", c("0", "25", "50", "75", "100"),
                         "Lowest category (0)", "Highest category (100)") /    # / = on top of each other
              plot_probs("Income", "Income quintile", paste0("Q", 1:5),
                         "Poorest quintile", "Richest quintile")
p1_stacked
ggsave("figures/fig1_pred_probs_stacked.png", p1_stacked, width = 7, height = 8, dpi = 600,
       bg = "white", device = ragg::agg_png)               # narrower and taller than the side-by-side version

p1 <- plot_probs("FLI",    "Financial Life Index category", c("0", "25", "50", "75", "100"),
                 "Lowest category (0)", "Highest category (100)") |   # side by side
      plot_probs("Income", "Income quintile", paste0("Q", 1:5),
                 "Poorest quintile", "Richest quintile")
p1
save_fig("fig1_pred_probs_qual.png", p1, width = page_w, height = 3.5, scale = 1.6)   # page width


# ---- 4. FIGURE 2: IWISE OR OVERALL ------------------------------------------
# Point + thin bar: fixed IWISE OR with 95% CI (the average country-year).
# Wide band: range that covers 95% of country-year ORs,
# exp(beta +/- 1.96 * SD of the random slope).
iwise_range <- bind_rows(lapply(mods, function(m) {
  cf <- coef(summary(m))["iwisescore", ]                    # estimate and SE of IWISE
  sd_slope <- attr(VarCorr(m)$country_year, "stddev")["iwisescore"]   # SD of the random slope
  tibble(b = cf["Estimate"], se = cf["Std. Error"], sd_slope = unname(sd_slope))
}), .id = "outcome") %>%
  mutate(OR       = exp(or_unit * b),
         lo       = exp(or_unit * (b - 1.96 * se)),         # 95% CI of the average OR
         hi       = exp(or_unit * (b + 1.96 * se)),
         range_lo = exp(or_unit * (b - 1.96 * sd_slope)),   # 95% of country-year ORs
         range_hi = exp(or_unit * (b + 1.96 * sd_slope)),
         outcome  = factor(outcome, levels = rev(names(mods))))   # FLI on top
print(iwise_range)

col_ci <- text_on(col_blue)                                 # most readable on the blue: black

p2 <- ggplot(iwise_range, aes(y = outcome)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +    # no association
  geom_segment(aes(x = range_lo, xend = range_hi, yend = outcome),
               linewidth = 8, colour = col_blue, lineend = "round") +     # country-year range
  geom_segment(aes(x = lo, xend = hi, yend = outcome),
               linewidth = 0.9, colour = col_ci) +                        # 95% CI
  geom_point(aes(x = OR), size = 3, shape = 21, fill = col_ci, colour = "white", stroke = 0.8) +  # average OR
  geom_text(aes(x = OR, label = sprintf("%.3f", OR)), nudge_y = 0.2,
            fontface = "bold", colour = "black", size = 4, family = font) +   # average OR, above the point
  geom_text(aes(x = range_lo, label = sprintf("%.3f", range_lo)), hjust = 1.7,
            size = 3.6, colour = "black", family = font) +                # left of the band
  geom_text(aes(x = range_hi, label = sprintf("%.3f", range_hi)), hjust = -0.7,
            size = 3.6, colour = "black", family = font) +                # right of the band
  scale_x_continuous(expand = expansion(mult = 0.18)) +                   # room for the numbers
  labs(x = or_lab(), y = NULL) +
  theme(axis.text.y = element_text(size = 13, colour = "grey15")) +
  theme_x_black
p2
save_fig("fig2_iwise_overall_qual.png", p2, width = 6.5, height = 2.8)   # size as before (not page width)


# ---- 5. FIGURE 3: IWISE OR FOR EVERY COUNTRY-YEAR ---------------------------
# Country-year OR = exp(beta + u_j), u_j = predicted random slope (conditional
# mode). Approximate 95% interval: SE = sqrt(SE(beta)^2 + conditional variance
# of u_j). It ignores the covariance of beta and u_j, so read it as a guide.
# Labels: country name, plus the country_year code where a country has
# several waves. If you have a survey-year column, set v.year to its name.
v.country_name <- "country_name"
v.year         <- NULL                          # e.g. "YEAR_WAVE"

cy_labels <- function(d) {
  lab  <- d %>% distinct(country_year, .keep_all = TRUE)   # one row per country-year
  name <- if (v.country_name %in% names(lab)) as.character(lab[[v.country_name]]) else as.character(lab$country_year)
  if (!is.null(v.year)) name <- paste(name, lab[[v.year]]) # add the survey year
  dup  <- name %in% name[duplicated(name)]                 # same name twice -> add the code
  name[dup] <- paste0(name[dup], " (", lab$country_year[dup], ")")
  tibble(country_year = as.character(lab$country_year), label = name)
}

by_cy <- bind_rows(lapply(names(mods), function(o) {
  m  <- mods[[o]]
  re <- ranef(m)$country_year                               # predicted random effects
  cv <- condVar(m)$country_year                             # their conditional variances
  cf <- coef(summary(m))["iwisescore", ]
  tibble(outcome      = o,
         country_year = rownames(re),
         u            = re$iwisescore,
         se           = sqrt(cf["Std. Error"]^2 + cv$iwisescore)) %>%
    mutate(OR = exp(or_unit * (cf["Estimate"] + u)),
           lo = exp(or_unit * (cf["Estimate"] + u - 1.96 * se)),
           hi = exp(or_unit * (cf["Estimate"] + u + 1.96 * se))) %>%
    left_join(cy_labels(if (o == "FLI") d.fl else d.inc), by = "country_year")
}))
write.csv(by_cy, "iwise_by_country.csv", row.names = FALSE)

# Numbers for the text: how many country-years below / above 1
by_cy %>%
  group_by(outcome) %>%
  summarise(n             = n(),
            OR_below_1    = sum(OR < 1),
            OR_above_1    = sum(OR > 1),
            CI_includes_1 = sum(lo <= 1 & hi >= 1),         # interval crosses 1
            CI_below_1    = sum(hi < 1),                    # clearly negative
            CI_above_1    = sum(lo > 1))                    # clearly positive

# Country-years with an OR above 1
by_cy %>%
  filter(OR > 1) %>%
  arrange(outcome, desc(OR)) %>%
  mutate(across(c(OR, lo, hi), ~ round(.x, 3)),
         ci_includes_1 = lo <= 1 & hi >= 1) %>%             # TRUE = not clearly above 1
  select(outcome, label, OR, lo, hi, ci_includes_1) %>%
  print(n = Inf)

col_range <- blue_tint[10]                                  # background band: very light blue
col_avg   <- blue_tint[60]                                  # average OR line: medium blue
col_dot   <- blue_shade[50]                                 # points: dark blue

plot_cy <- function(o, title) {
  d   <- filter(by_cy, outcome == o) %>% mutate(label = reorder(label, OR))   # sorted by OR
  avg <- filter(iwise_range, outcome == o)
  ggplot(d, aes(OR, label)) +
    geom_blank() +                                          # sets up the axes before the shading
    annotate("rect", xmin = avg$range_lo, xmax = avg$range_hi, ymin = -Inf, ymax = Inf,
             fill = col_range) +                            # 95% range from Figure 2
    geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +  # no association
    geom_vline(xintercept = avg$OR, colour = col_avg, linewidth = 1) +    # average OR
    geom_linerange(aes(xmin = lo, xmax = hi), colour = "grey55") +        # 95% interval
    geom_point(size = 1.8, colour = col_dot) +              # country-year OR
    labs(title = title, x = or_lab(" (95% interval)"), y = NULL) +
    theme(axis.text.y = element_text(size = 9, colour = "grey15")) +      # country names (7.5 before; 9 = readable at page width)
    theme_x_black
}

p3 <- plot_cy("FLI", "Financial Life Index") | plot_cy("Income", "Income quintile")
p3
save_fig("fig3_iwise_by_country_qual.png", p3, width = page_w, height = 9, scale = 1.6)   # page width; 9 in tall (lower if it doesn't fit with the caption)


# ---- 6. FIGURE 4: IWISE OR ACROSS COUNTRY INCOME GROUPS ---------------------
# One dot per country-year, grouped by World Bank income group.
# CHECK the group labels first: table(d.fl$country_income_group).
# If they are written differently, adjust inc_lev (order: poorest first).
inc_lev <- c("Low income", "Lower middle income", "Upper middle income", "High income")
table(d.fl$country_income_group, useNA = "ifany")

grp <- bind_rows(FLI    = distinct(d.fl,  country_year, country_income_group),   # one row per country-year
                 Income = distinct(d.inc, country_year, country_income_group),
                 .id = "outcome") %>%
  mutate(country_year = as.character(country_year))         # same type as in by_cy

by_grp <- by_cy %>%
  left_join(grp, by = c("outcome", "country_year")) %>%
  mutate(country_income_group = factor(country_income_group,
                                       levels = rev(intersect(inc_lev, unique(country_income_group)))),   # poorest on top
         outcome = recode(outcome, FLI = "Financial Life Index", Income = "Income quintile"))

by_grp %>% group_by(outcome, country_income_group) %>%     # numbers behind the figure
  summarise(n = n(), median_OR = median(OR), .groups = "drop") %>% print()

set.seed(1)                                                 # same jitter every run
p4 <- ggplot(by_grp, aes(OR, country_income_group)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +    # no association
  geom_boxplot(outlier.shape = NA, width = 0.5, fill = purple_tint[12],
               colour = purple_tint[45]) +                  # light lavender box, soft purple outline
  geom_jitter(height = 0.12, width = 0, size = 1.8, colour = col_purple, alpha = 0.75) +  # one dot per country-year
  facet_wrap(~ outcome) +
  labs(x = or_lab(" (one dot = one country-year)"), y = NULL) +
  theme_x_black +
  theme(strip.text    = element_text(colour = "black", face = "bold", size = 13, hjust = 0),
        axis.text.y   = element_text(size = 11, colour = "grey15"),
        panel.spacing = unit(1.5, "lines"))
p4
save_fig("fig4_iwise_by_income_group_qual.png", p4, width = page_w, height = 2.85, scale = 1.6)   # page width; same look as 10 x 4.5


# ---- 7. FIGURE 5: INDIVIDUAL-LEVEL COVARIATES -------------------------------
# Names = coefficient names in the model, values = labels in the figure (top to bottom).
# INDEX_FS is left out: uncomment its line to show it.
cov_labels <- c(
  "iwisescore"                     = "IWISE score, +12 point",
  "femaleFemale"                   = "Female (vs male)",
  "urban_impPeri-urban/urban"      = "Peri-urban/urban (vs rural)",
  "age_gp_profile25-34"            = "Age 25-34 (vs 15-24)",
  "age_gp_profile35-49"            = "Age 35-49",
  "age_gp_profile50+"              = "Age 50+",
  "maritalstatusMarried/partnered" = "Married/partnered (vs single)",
  "maritalstatusSep/div/widowed"   = "Sep./div./widowed",
  "hhsize_c"                       = "Household size, +1 person",
  "employmentUnderemployed"        = "Underemployed (vs employed)",
  "employmentUnemployed"           = "Unemployed",
  "employmentOut of workforce"     = "Out of workforce",
  "educationSecondary"             = "Secondary (vs elementary)",
  "educationCollege"               = "College"
  , "INDEX_FS"                   = "Food & Shelter index, +1 point"
)

cov_or <- bind_rows(lapply(mods, function(m) {
  cf <- coef(summary(m))                                    # estimates and SEs
  miss <- setdiff(names(cov_labels), rownames(cf))
  if (length(miss)) stop("Not in the model: ", paste(miss, collapse = ", "))   # check the names
  tibble(term = names(cov_labels), b = cf[term, "Estimate"], se = cf[term, "Std. Error"])
}), .id = "outcome") %>%
    mutate(k  = ifelse(term == "iwisescore", 12, 1),                             # IWISE per 12 points, rest per 1 unit
         OR = exp(k * b), lo = exp(k * (b - 1.96 * se)), hi = exp(k * (b + 1.96 * se)),   # 95% Wald CI
         label = factor(cov_labels[term], levels = rev(cov_labels)),          # first label on top
         outcome = recode(outcome, FLI = "Financial Life Index", Income = "Income quintile"))
stripe_rows <- tibble(y = seq(length(cov_labels), 1, by = -2))   # every second row, from the top

p5 <- ggplot(cov_or, aes(OR, label)) +
  geom_blank() +                                            # sets up the axes before the stripes
  annotate("rect", xmin = 1e-3, xmax = 1e3, ymin = stripe_rows$y - 0.5, ymax = stripe_rows$y + 0.5,
           fill = col_stripe) +                             # alternating row stripes
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +    # no association
  geom_linerange(aes(xmin = lo, xmax = hi), colour = "black", linewidth = 0.6) +   # 95% CI
  geom_point(size = 2.4, colour = "black") +                # OR
  geom_text(aes(x = Inf, label = sprintf("%.3f", OR)), hjust = 1.2, size = 3.6, family = font) +   # OR value on the right
  scale_x_log10(breaks = c(0.5, 1, 2, 4), labels = c("0.5", "1", "2", "4")) +
  coord_cartesian(xlim = c(0.35, 10)) +                     # room on the right for the values
  facet_wrap(~ outcome) +
  labs(x = "Odds ratio (log scale), 95% CI", y = NULL) +
  theme(strip.text    = element_text(colour = "black", face = "bold", size = 13, hjust = 0),
        axis.text.y   = element_text(size = 11, colour = "grey15"),
        axis.line.x   = element_line(colour = "grey70"),
        panel.spacing = unit(1.5, "lines"))
p5
save_fig("fig5_covariates_association.png", p5, width = page_w, height = 4.1, scale = 1.6)   # page width; same look as 10 x 6.5


# ---- 8. CHECK: REFIT WITH IWISE IN 12-POINT STEPS ---------------------------
# iwise12 = iwisescore / 12, so its OR is the OR per 12 points directly.
# The model is the same, only rescaled. Expected:
#   exp(beta_iwise12) = exp(12 * beta_iwisescore), same CI
#   SD of the random slope x 12, same logLik, same probabilities.
# Differences beyond rounding = an error in the calculation, or a model that
# hasn't converged. Same data, weights and settings as 08.1.
d.fl  <- mutate(d.fl,  iwise12 = iwisescore / 12)
d.inc <- mutate(d.inc, iwise12 = iwisescore / 12)

ctrl <- clmm.control(method = "nlminb", maxIter = 200, maxLineIter = 200,
                     iter.max = 1000, eval.max = 2000)       # same as 08.1

specs12 <- lapply(fits, function(m) {                       # same formula, iwisescore -> iwise12
  f <- gsub("\\biwisescore\\b", "iwise12", deparse1(formula(m)))
  list(formula = f, data = if (all.vars(formula(m))[1] == "FLI_3item") "d.fl" else "d.inc")
})
for (nm in names(specs12)) cat(sprintf("%-8s %s\n", nm, specs12[[nm]]$formula))   # check

fit12 <- function(s, name, datasets) {
  t0 <- Sys.time()
  m  <- tryCatch(clmm(as.formula(s$formula), data = datasets[[s$data]], weights = w_fit,
                      link = "logit", Hess = TRUE, nAGQ = 1, control = ctrl),
                 error = function(e) e)
  attr(m, "runtime_min") <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  saveRDS(m, paste0("fit12_", name, ".rds"))                # saved straight away
  m
}

if (file.exists("models_iwise12.rds")) {                    # already refitted: just load
  fits12 <- readRDS("models_iwise12.rds")
} else {                                                    # slow: one model per core
  plan(multisession, workers = min(length(specs12), parallelly::availableCores(omit = 1)))
  fits12 <- future_imap(specs12, fit12, datasets = list(d.fl = d.fl, d.inc = d.inc),
                        .options = furrr_options(seed = TRUE, packages = "ordinal"))
  plan(sequential)
  saveRDS(fits12, "models_iwise12.rds")
}

check12 <- bind_rows(lapply(names(fits), function(nm) {
  m1 <- fits[[nm]]; m12 <- fits12[[nm]]
  if (inherits(m12, "error")) return(tibble(model = nm, error = conditionMessage(m12)))
  c1  <- coef(summary(m1))["iwisescore", ]; c12 <- coef(summary(m12))["iwise12", ]
  sd1  <- attr(VarCorr(m1)$country_year,  "stddev")["iwisescore"]
  sd12 <- attr(VarCorr(m12)$country_year, "stddev")["iwise12"]
  p_diff <- max(abs(pred_ref(m1, iwise_vals)$prob -                         # probabilities at 0, 12, 24, 36
                    pred_ref(m12, iwise_vals, x = "iwise12", per = 12)$prob))
  tibble(model          = nm,
         OR12_calc      = exp(12 * c1["Estimate"]),                         # from the original model
         OR12_refit     = exp(c12["Estimate"]),                             # from the refit
         lo_calc        = exp(12 * (c1["Estimate"] - 1.96 * c1["Std. Error"])),
         lo_refit       = exp(c12["Estimate"] - 1.96 * c12["Std. Error"]),
         hi_calc        = exp(12 * (c1["Estimate"] + 1.96 * c1["Std. Error"])),
         hi_refit       = exp(c12["Estimate"] + 1.96 * c12["Std. Error"]),
         sd_slope_calc  = 12 * unname(sd1),                                 # NA for m.inc.0 (no slope)
         sd_slope_refit = unname(sd12),
         logLik_orig    = as.numeric(logLik(m1)),
         logLik_refit   = as.numeric(logLik(m12)),
         max_prob_diff  = p_diff,                                           # largest difference, 0-1 scale
         optimiser      = m12$optRes$message,
         error          = NA_character_)
}))
print(as.data.frame(check12), digits = 5)
write.csv(check12, "check_iwise12.csv", row.names = FALSE)
# Read: OR, CI and SD columns should agree to about 3 decimals, logLik to
# about 0.1, max_prob_diff < 0.001. Larger differences: check the optimiser
# message of both fits (Section 1 and here).



theme_hist <- theme_minimal(base_size = 14, base_family = font) +
  theme(panel.grid          = element_blank(),
        panel.grid.major.y  = element_line(colour = "grey90", linewidth = 0.3),
        axis.line.x         = element_line(colour = "black"),
        axis.ticks.x        = element_line(colour = "black"),
        axis.text           = element_text(colour = "black", size = 12),
        axis.title          = element_text(colour = "black", size = 13),
        plot.title          = element_text(colour = "black", face = "bold", size = 15, hjust = 0.5),
        plot.title.position = "plot")                        # title centred over the whole figure

y_counts <- scale_y_continuous(labels = scales::label_comma(),
                               expand = expansion(mult = c(0, 0.05)))

save_fig <- function(file, plot, width, height) {            # 600 dpi PNG, same device as Figure 1
  ggsave(file.path("figures", file), plot, width = width, height = height,
         dpi = 600, bg = "white", device = ragg::agg_png)
}

# IWISE histogram for one sample
hist_iwise <- function(d, title) {
  ggplot(d, aes(iwisescore)) +
    geom_histogram(binwidth = 1, boundary = -0.5, fill = col_iw,
                   colour = "white", linewidth = 0.2) +      # one bar per score
    geom_vline(xintercept = 12, linetype = "dashed", colour = "grey30", linewidth = 0.6) +   # cut-off
    scale_x_continuous(breaks = seq(0, 36, 6), expand = c(0.01, 0)) +
    y_counts +
    labs(title = title, x = "IWISE score (0–36)", y = "Number of respondents") +
    theme_hist
}

# 1. IWISE, FLI sample
p_iw_fl  <- hist_iwise(d.fl,  "IWISE score: FLI sample")

# 2. IWISE, income quintile sample
p_iw_inc <- hist_iwise(d.inc, "IWISE score: income quintile sample")

# 3. FLI categories (FLI sample)
p_fl <- ggplot(d.fl, aes(factor(FLI_3item), fill = factor(FLI_3item))) +
  geom_bar(width = 0.75) +
  scale_fill_manual(values = col_cat, guide = "none") +
  y_counts +
  labs(title = "Financial Life Index", x = "Category", y = "Number of respondents") +
  theme_hist

# 4. Income quintiles (income quintile sample)
p_inc <- ggplot(d.inc, aes(factor(INCOME_5), fill = factor(INCOME_5))) +
  geom_bar(width = 0.75) +
  scale_fill_manual(values = col_cat, guide = "none") +
  scale_x_discrete(labels = paste0("Q", 1:5)) +
  y_counts +
  labs(title = "Income quintile", x = "Quintile", y = "Number of respondents") +
  theme_hist


p_iw_fl
p_iw_inc
p_fl
p_inc


# Separate files
save_fig("hist_iwise_fli.png",    p_iw_fl,  width = 7, height = 4)
save_fig("hist_iwise_income.png", p_iw_inc, width = 7, height = 4)
save_fig("hist_fli.png",          p_fl,     width = 6, height = 4)
save_fig("hist_income.png",       p_inc,    width = 6, height = 4)

# Combined: left = FLI sample, right = income quintile sample
p_all <- (p_iw_fl | p_iw_inc) / (p_fl | p_inc)
save_fig("hist_by_sample.png", p_all, width = 13, height = 8)