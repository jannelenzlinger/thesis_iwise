# =============================================================================
# 08.4_sensitivity_figures.R
# Summary table and forest plots for the sensitivity analyses (08.3).
#   Table S1  : main model vs. categorical IWISE, cut-off >= 12 and the FLI items
#   Table S2  : OR per point of each IWISE item (appendix)
#   Figure S1 : forest plot, OR per point of each IWISE item, FLI and income
#   Figure S2 : forest plot, IWISE OR for the FLI index and its three items
# Style as in 08.2: MetBrewer "Archambault", Times New Roman, black headings,
# black points on light-blue row stripes (as Figure 5).
# Input : sens_results.csv (08.3), models_final.rds (08.1)
# Output: tables/table_s1_sensitivity.csv, tables/table_s2_items.csv,
#         figures/figS1_iwise_items.png, figures/figS2_fli_items.png
# =============================================================================


# ---- 0. PACKAGES ------------------------------------------------------------
library(tidyverse)                                             # dplyr, tidyr, ggplot2, readr
library(ordinal)                                               # needed to read the clmm objects in models_final.rds
# ragg is used through ragg::agg_png (install.packages("ragg") if missing)


# ---- 1. SETTINGS ------------------------------------------------------------
dir.create("figures", showWarnings = FALSE)                    # output folder for figures
dir.create("tables",  showWarnings = FALSE)                    # output folder for tables

dash <- intToUtf8(8211)                                        # en dash (–), built from its code number: safe in any file encoding
fmt  <- function(OR, lo, hi) enc2utf8(sprintf("%.2f (%.2f%s%.2f)", OR, lo, dash, hi))   # "0.94 (0.93–0.95)", marked as UTF-8

or_unit <- 1                                                   # continuous IWISE: OR per 1 point, as in 08.2 (10 = per 10 points)
font    <- "Times New Roman"                                   # same font as 08.2

# Colours: MetBrewer "Archambault", as in 08.2
col_cat    <- c("#ab3329", "#ed968c", "#f9d14a", "#88a0dc", "#381a61")   # full palette as in 08.2 (lowest -> highest)
col_blue   <- col_cat[4]                                       # light blue of the scheme
blue_shade <- colorRampPalette(c(col_blue, "black"))(100)      # darker versions of the blue (as 08.2)
col_main   <- blue_shade[50]                                   # dark blue: highlights the main model in Figure S2
col_stripe <- "#EEF1FA"                                        # very light blue row stripes (as Figure 5)

theme_set(theme_minimal(base_size = 12, base_family = font) +  # same base theme as 08.2
            theme(panel.grid  = element_blank(),               # no grid lines
                  plot.title  = element_text(colour = "black", face = "bold", size = 14),   # black bold titles
                  axis.title  = element_text(colour = "grey30", size = 10),             # grey axis titles
                  strip.text  = element_text(colour = "black", face = "bold", size = 13, hjust = 0),   # facet labels as Figure 5
                  axis.text.y = element_text(size = 11, colour = "grey15"),             # row labels
                  axis.line.x = element_line(colour = "grey70"),                        # x-axis line as Figure 5
                  panel.spacing = unit(1.5, "lines"),                                   # space between facets
                  plot.caption  = element_text(hjust = 0, size = 9, colour = "grey30")))   # left-aligned footnote

# Saves every figure like 08.2: 600 dpi PNG with ragg; 6.3 inches = page width
save_fig <- function(file, plot, width, height, scale = 1) {   # file name, plot, size in inches, scale
  ggsave(file.path("figures", file), plot, width = width, height = height, scale = scale,   # size on the page
         dpi = 600, bg = "white", device = ragg::agg_png)      # sharp PNG that keeps the font
}

# Labels. Names = variable names in the data, values = labels in table/figure.
item_lab <- c(iwise_worry     = "Worry",                       # psychological well-being
              iwise_angry     = "Anger",
              iwise_shame     = "Shame",
              iwise_interrupt = "Interrupted supply",          # daily living
              iwise_plans     = "Changed plans",
              iwise_clothes   = "Could not wash clothes",
              iwise_food      = "Changed food",                # food and water intake
              iwise_drink     = "Not enough drinking water",   # !! CHECK name, as in 08.3
              iwise_sleep     = "Went to sleep thirsty",
              iwise_none      = "No useable water at all",
              iwise_hands     = "Could not wash hands",        # hygiene
              iwise_body      = "Could not wash body")
iwise4 <- c("iwise_worry", "iwise_plans", "iwise_hands", "iwise_drink")   # IWISE-4 items (Bethancourt et al., 2022)

fli_lab <- c("2319" = "Living comfortably on present income",   # key = item number (works for fli_ and s_ names)
             "30"   = "Satisfied with standard of living",
             "31"   = "Standard of living getting better")

fmt <- function(OR, lo, hi) sprintf("%.2f (%.2f–%.2f)", OR, lo, hi)   # "0.95 (0.93–0.97)"


# ---- 2. DATA ----------------------------------------------------------------
res <- read.csv("sens_results.csv") %>%                        # results from 08.3, one row per IWISE term
  mutate(out = case_when(outcome == "FLI_3item" ~ "FLI",       # short outcome names
                         outcome == "INCOME_5"  ~ "Income",
                         TRUE                   ~ "FLI item")) # S4: the binary FLI items

res %>% filter(!is.na(error) | !converged) %>%                 # check first: failed or non-converged fits
  distinct(model, converged, error)                            # 0 rows = all fine

# Main models (08.1): IWISE estimate of the fully adjusted models
fits <- readRDS("models_final.rds")                            # m.fl.0, m.fl.1, m.inc.0, m.inc.1
main <- map(c(FLI = "m.fl.1", Income = "m.inc.1"), function(nm) {   # the two adjusted models
  m <- fits[[nm]]                                              # one model
  if (any(grepl("wgi", names(m$beta), ignore.case = TRUE)))    # main model must match the sensitivity covariates
    warning(nm, " still contains WGI: refit it without WGI before comparing.")
  cf <- summary(m)$coefficients["iwisescore", ]                # estimate, SE, z, p of IWISE
  tibble(b = cf[[1]], se = cf[[2]], p = cf[[4]],               # log-OR, SE, p
         converged = TRUE)                                     # checked in 08.1
}) %>% list_rbind(names_to = "out")                            # one row per outcome
rm(fits); gc()                                                 # free the memory (the models are large)


# ---- 3. TABLE S1: MAIN MODEL VS. SENSITIVITY ANALYSES ----------------------
# OR (95% CI) per outcome. Continuous IWISE per `or_unit` points; categories
# vs. no-to-marginal; cut-off >= 12 vs. < 12. "-" = not estimated.
# † = model did not converge (see 08.3).
or_cols <- function(d, k = 1) {                                # adds OR and Wald 95% CI, k = units of the predictor
  mutate(d, OR = exp(k * b),                                   # odds ratio
            lo = exp(k * (b - 1.96 * se)),                     # lower CI limit
            hi = exp(k * (b + 1.96 * se)))                     # upper CI limit
}
unit_txt <- if (or_unit == 1) "per point" else paste("per", or_unit, "points")   # text for the row labels

tab_long <- bind_rows(                                         # all rows of the table, long format
  main %>% or_cols(or_unit) %>%                                # main model
    mutate(order = 1, spec = paste0("Main model: continuous IWISE (", unit_txt, ")")),
  res %>% filter(analysis == "S2 categorical") %>% or_cols() %>%   # categorical IWISE, one row per category
    mutate(order = 2, spec = paste0("Categorical IWISE: ", sub("^iwise_cat", "", term),
                                    " vs. no-to-marginal (0–2)")),
  res %>% filter(analysis == "S3 cut-off 12") %>% or_cols() %>%    # binary cut-off
    mutate(order = 3, spec = "IWISE ≥ 12 vs. < 12"),
  res %>% filter(analysis == "S4 FLI item") %>% or_cols(or_unit) %>%   # FLI items (FLI column only)
    mutate(order = 4, out = "FLI",
           spec = paste0("FLI item, binary: ", fli_lab[sub("^(fli_|s_)", "", outcome)],
                         " (", unit_txt, ")"))
) %>%
  mutate(cell = paste0(fmt(OR, lo, hi), ifelse(converged %in% FALSE, " †", "")))   # text cell, † if not converged

tab_s1 <- tab_long %>%                                         # wide: one row per specification
  select(order, spec, out, cell) %>%                           # only what the table needs
  pivot_wider(names_from = out, values_from = cell, values_fill = "–") %>%   # FLI and Income columns
  arrange(order) %>%                                           # main model first
  select(Specification = spec, `FLI: OR (95% CI)` = FLI, `Income: OR (95% CI)` = Income)   # final column names
print(tab_s1, n = Inf, width = Inf)                            # show in the console
write_excel_csv(tab_s1, "tables/table_s1_sensitivity.csv")     # CSV that Excel/Word open with the right characters


# ---- 4. TABLE S2 AND FIGURE S1: THE 12 IWISE ITEMS --------------------------
items <- res %>%                                               # item models only
  filter(analysis == "S1 item") %>%
  or_cols() %>%                                                # OR per 1 point of the item (0-3)
  mutate(label = coalesce(item_lab[predictor], predictor))     # readable label (raw name if not in item_lab)

ord <- items %>% filter(out == "FLI") %>% arrange(desc(OR)) %>% pull(label)  # order by FLI OR: strongest (lowest) at the bottom
items <- mutate(items, label = factor(label, levels = ord))   # same row order in both panels

tab_s2 <- items %>%                                            # appendix table: one row per item
  mutate(cell = paste0(fmt(OR, lo, hi), ifelse(converged %in% FALSE, " †", ""))) %>%
  select(label, out, cell) %>%
  pivot_wider(names_from = out, values_from = cell) %>%        # FLI and Income columns
  arrange(desc(label)) %>%                                     # same order as the figure, top to bottom
  rename(`IWISE item` = label, `FLI: OR (95% CI)` = FLI, `Income: OR (95% CI)` = Income)
print(tab_s2, n = Inf, width = Inf)                            # show in the console
write_excel_csv(tab_s2, "tables/table_s2_items.csv")           # save

stripe_rows <- seq(nlevels(items$label), 1, by = -2)           # every second row, from the top
x_room <- function(lo, hi, share) {                            # x range: CIs use `share` of the width, the rest is room for text
  r <- log(c(min(lo, 1), max(hi, 1)))                          # data range on the log scale, always incl. OR = 1
  exp(c(r[1] - 0.02 * diff(r), r[1] + diff(r) / share))        # small margin left, text space right
}
x_lim <- x_room(items$lo, items$hi, 0.85)                      # CIs in the left 85%, values on the right

items <- mutate(items, out = recode(out, FLI = "Financial Life Index", Income = "Income quintile"))   # facet titles

pS1 <- ggplot(items, aes(OR, label)) +                         # x = OR, y = item
  geom_blank() +                                               # sets up the axes before the stripes
  annotate("rect", xmin = 1e-3, xmax = 1e3,                    # alternating row stripes (as Figure 5)
           ymin = stripe_rows - 0.5, ymax = stripe_rows + 0.5, fill = col_stripe) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +   # no association
  geom_linerange(aes(xmin = lo, xmax = hi), colour = "black", linewidth = 0.6) +   # 95% CI
  geom_point(size = 2.4, colour = "black") +                   # OR
  geom_text(aes(x = Inf, label = sprintf("%.2f", OR)),         # OR value on the right
            hjust = 1.2, size = 3.6, family = font) +
  scale_x_log10(breaks = scales::breaks_pretty(n = 4)) +       # log scale, a few readable ticks
  coord_cartesian(xlim = x_lim) +                              # fixed range, values fit on the right
  facet_wrap(~ out) +                                          # FLI and income side by side
  labs(x = "Odds ratio per 1-point increase in item score (0–3), log scale, 95% CI",
       y = NULL)
pS1                                                            # show the figure
save_fig("fig7_iwise_items.png", pS1, width = 6.3, height = 4.1, scale = 1.6)   # page width, same look as Figure 5



# ---- 5. FIGURE S2: FLI INDEX AND ITS THREE ITEMS ----------------------------
# Same IWISE predictor (continuous) in all rows. Main model = ordinal FLI
# (dark blue diamond); items = binary logistic models (black points).
fli <- bind_rows(                                              # one row per outcome
  main %>% filter(out == "FLI") %>% or_cols(or_unit) %>%       # main model
    mutate(label = "Financial Life Index (ordinal, main model)"),
  res %>% filter(analysis == "S4 FLI item") %>% or_cols(or_unit) %>%   # the three binary items
    mutate(label = fli_lab[sub("^(fli_|s_)", "", outcome)])
) %>%
  mutate(label = factor(label, levels = rev(label)))           # main model on top

pS2 <- ggplot(fli, aes(OR, label)) +                           # x = OR, y = outcome
  geom_blank() +                                               # sets up the axes before the stripes
  annotate("rect", xmin = 1e-3, xmax = 1e3,                    # alternating row stripes
           ymin = c(4, 2) - 0.5, ymax = c(4, 2) + 0.5, fill = col_stripe) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +   # no association
  geom_linerange(aes(xmin = lo, xmax = hi), colour = "black", linewidth = 0.6) +   # 95% CI
  geom_point(size = 2.4, colour = "black") +                   # OR (same as the other forest plots)
   geom_text(aes(x = Inf, label = sprintf("%.2f", OR)),         # OR value on the right (as in the other forest plots)
            hjust = 1.2, size = 3.6, family = font) +
  scale_x_log10(breaks = scales::breaks_pretty(n = 4)) +       # log scale
  coord_cartesian(xlim = x_room(fli$lo, fli$hi, 0.6)) +        # CIs in the left 60%, OR (95% CI) text on the right
  labs(title = "Financial Life Index Items",                   # figure title (bold black, from the theme)
       x = paste0("IWISE odds ratio ", unit_txt, ", log scale, 95% CI"),
       y = NULL,
       caption = "Items: 1 = positive answer, 0 = otherwise; multilevel logistic regression (lme4::glmer).")
pS2                                                            # show the figure
save_fig("fig6_fli_items.png", pS2, width = 6.3, height = 2.5, scale = 1.6)   # page width; taller for the title



# potential solution for table problem

stepwise_or <- function(file) {                                # step-wise ORs for one categorical model
  m  <- readRDS(file)$fit                                      # load the saved model
  tm <- c("iwise_catLow", "iwise_catModerate", "iwise_catHigh")# coefficient names of the categories
  b  <- m$beta[tm]                                             # log-ORs vs. no-to-marginal
  V  <- vcov(m)[tm, tm]                                        # their variances and covariances
  C  <- rbind("Low vs. no-to-marginal" = c( 1, 0, 0),          # each row = one comparison
              "Moderate vs. low"       = c(-1, 1, 0),          # moderate minus low
              "High vs. moderate"      = c( 0,-1, 1))          # high minus moderate
  est <- drop(C %*% b)                                         # log-OR of each comparison
  se  <- sqrt(diag(C %*% V %*% t(C)))                          # SE, accounting for the covariance
  rm(m); gc()                                                  # free the memory (the model is large)
  tibble(comparison = rownames(C),                             # one row per comparison
         OR = exp(est), lo = exp(est - 1.96 * se), hi = exp(est + 1.96 * se))   # OR with Wald 95% CI
}

steps <- bind_rows(                                            # both outcomes in one table
  "Financial Life Index" = stepwise_or("models/sensitivity/cat_fl.rds"),
  "Income quintile"      = stepwise_or("models/sensitivity/cat_inc.rds"),
  .id = "outcome")                                             # column with the outcome name
steps %>% mutate(across(c(OR, lo, hi), ~ round(.x, 2)))        # print with 2 decimals



# ---- 5. FIGURE S2: FLI INDEX AND ITS THREE ITEMS (HALF PAGE WIDTH) ----------
fli_two <- c("2319" = "Living comfortably\non present income",   # item labels as in Table 7, split over two lines
             "30"   = "Satisfied with\nstandard of living",       # \n = line break
             "31"   = "Standard of living\ngetting better")

fli <- bind_rows(                                              # one row per outcome
  main %>% filter(out == "FLI") %>% or_cols(or_unit) %>%       # main model
    mutate(label = "Overall index"),
  res %>% filter(analysis == "S4 FLI item") %>% or_cols(or_unit) %>%   # the three binary items
    mutate(label = fli_two[sub("^(fli_|s_)", "", outcome)])
) %>%
  mutate(label = factor(label, levels = rev(label)))           # overall index on top

pS2 <- ggplot(fli, aes(OR, label)) +                           # x = OR, y = outcome
  geom_blank() +                                               # sets up the axes before the stripes
  annotate("rect", xmin = 1e-3, xmax = 1e3,                    # alternating row stripes
           ymin = c(4, 2) - 0.5, ymax = c(4, 2) + 0.5, fill = col_stripe) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +   # no association
  geom_linerange(aes(xmin = lo, xmax = hi), colour = "black", linewidth = 0.6) +   # 95% CI
  geom_point(size = 2.4, colour = "black") +                   # OR
  scale_x_log10(breaks = scales::breaks_pretty(n = 3)) +       # log scale, 3 ticks (narrow panel)
  coord_cartesian(xlim = x_room(fli$lo, fli$hi, 0.95)) +       # CIs fill the panel, OR = 1 always visible
  labs(x = "IWISE OR per point (log scale), 95% CI", y = NULL) +   # short axis title
  theme(axis.text.y  = element_text(size = 9, colour = "grey15", lineheight = 0.9),   # smaller labels, tight line spacing
        axis.title.x = element_text(size = 9))                 # smaller axis title
pS2                                                            # show the figure
save_fig("fig7_fli_items_half_width.png", pS2, width = 3.1, height = 2.4, scale = 1.3)   # half page width
