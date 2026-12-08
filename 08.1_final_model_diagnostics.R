# =============================================================================
# 08.1_final_model_diagnostics.R
# Diagnostics for the final models from 08.1 (one result per Methods sentence):
#
#   1. Convergence    condHess + max |gradient| (+ rel_max) from 08.1
#   2. Prop. odds     Brant tests on single-level ordinal models (polr)
#                     (+ the glmer cut-wise check from 08.1 Section 8, if saved)
#   3. Linearity      linear IWISE vs natural spline ns(iwisescore, 3),
#                     same covariates, weights and random part as m.*.1
#   4. Stability      random-slope models refitted with ucminf instead of nlminb
#   5. Random forest  results loaded from 08_rf_comparison.R
#   6. Appendix       figures (sans, Archambault) and Word tables (APA style)
#
#   Loads what already exists, fits only what is missing or outdated.
#   A saved fit is reused ONLY if its formula and sum of weights match the
#   final specification (old fits with WGI or other weights are refitted).
#
#   Needs:  models_final.rds, final_models_check.csv (from 08.1)
#   Uses if present: diag_<name>.rds (earlier run of this script),
#           iwise_shape.rds, models_slope_check.rds (older scripts),
#           po_check_summary.csv, po_cuts.rds (08.1), rf_cv_results.rds, rf_importance.rds
#   Saves:  diag_<name>.rds (each new fit), diagnostics_summary.rds, diag_*.csv,
#           figures/figA1_spline_iwise.png, figures/figA2_po_iwise.png (if po_cuts.rds exists),
#           tables/appendix_diagnostics.docx
# =============================================================================


# ---- 0. PACKAGES ------------------------------------------------------------
library(dplyr)                                  # data handling
library(tibble)                                 # tibble(), as_tibble()
library(ordinal)                                # clmm()
library(splines)                                # ns(): natural splines
library(future)                                 # parallel backend
library(furrr)                                  # future_imap()
library(ggplot2)                                # figures
library(flextable)                              # Word tables
library(officer)                                # Word document: titles, notes, saving
# also needed (not attached): MASS (polr), brant, ucminf, ragg


# ---- 1. SETUP ---------------------------------------------------------------
list2env(readRDS("data/iwise_data_prepared.rds"), envir = globalenv())   # d.fl, d.inc (with cc, w_fit)

x_iwise <- "iwisescore"                                    # predictor
x_indiv <- c("female", "urban_imp", "age_gp_profile", "maritalstatus",
             "hhsize_c", "employment", "education", "INDEX_FS")      # individual covariates
x_ctry  <- c("log_gdp_c", "bas_rate_pp", "daly_enteric_model_c")     # country-year covariates (no WGI)
re_slope <- "(1 + iwisescore | country_year)"              # random intercept + IWISE slope
re_int   <- "(1 | country_year)"                           # random intercept only

prep <- function(data, y) {                                # identical to 08.1, so the rows match
  data %>%
    filter(cc) %>%
    mutate(country_year = factor(country_year),
           across(all_of(y), ~ factor(.x, ordered = TRUE)))
}
d.fl  <- prep(d.fl,  "FLI_3item")
d.inc <- prep(d.inc, "INCOME_5")
datasets <- list(d.fl = d.fl, d.inc = d.inc)               # looked up by name in the specs

specs <- list(                                             # final models, as in 08.1
  m.fl.0  = list(y = "FLI_3item", data = "d.fl",  rhs = x_iwise,                     re = re_slope),
  m.fl.1  = list(y = "FLI_3item", data = "d.fl",  rhs = c(x_iwise, x_indiv, x_ctry), re = re_slope),
  m.inc.0 = list(y = "INCOME_5",  data = "d.inc", rhs = x_iwise,                     re = re_int),
  m.inc.1 = list(y = "INCOME_5",  data = "d.inc", rhs = c(x_iwise, x_indiv, x_ctry), re = re_slope)
)
make_formula <- function(s) as.formula(paste(s$y, "~", paste(c(s$rhs, s$re), collapse = " + ")))
ctrl <- clmm.control(method = "nlminb", maxIter = 200, maxLineIter = 200,
                     iter.max = 1000, eval.max = 2000)     # raised limits from 08.1

fits <- readRDS("models_final.rds")                        # m.fl.0, m.fl.1, m.inc.0, m.inc.1
dir.create("figures", showWarnings = FALSE)                # output folder for figures
dir.create("tables",  showWarnings = FALSE)                # output folder for the Word tables

# ---- 1b. STYLE: FIGURES AND TABLES ------------------------------------------
font_fig <- "sans"                                         # figures: sans (Arial on Windows)
font_tab <- "Times New Roman"                              # Word tables: same font as Tables 6 and 7

# Colours: MetBrewer "Archambault" (MetBrewer::MetPalettes$Archambault[[1]])
col_cat    <- c("#ab3329", "#ed968c", "#f9d14a", "#88a0dc", "#381a61")   # brick red, salmon, yellow, light blue, dark purple
col_spline <- col_cat[5]                                   # dark purple: spline curve and its CI band
col_lin    <- col_cat[1]                                   # brick red: linear fit / clmm estimate
col_stripe <- "#EEF1FA"                                    # very light blue row stripes (as Figure 5)

theme_set(theme_minimal(base_size = 12, base_family = font_fig) +   # base theme for all figures
            theme(panel.grid    = element_blank(),         # no grid lines
                  strip.text    = element_text(colour = "black", face = "bold", size = 13, hjust = 0),   # facet titles
                  axis.text     = element_text(colour = "black"),   # tick labels
                  axis.title    = element_text(colour = "black", size = 10),   # axis titles
                  axis.line     = element_line(colour = "black"),   # axis lines
                  legend.position = "top", legend.justification = "left",   # legend above the panels
                  panel.spacing = unit(1.5, "lines")))     # space between panels

save_fig <- function(file, plot, width, height, scale = 1) {   # same saving as 08.2: 600 dpi PNG with ragg
  ggsave(file.path("figures", file), plot, width = width, height = height, scale = scale,
         dpi = 600, bg = "white", device = ragg::agg_png)
}

lab_out   <- c(FLI_3item = "Financial Life Index", INCOME_5 = "Income quintile")   # outcome labels
lab_model <- c(m.fl.0  = "Financial Life Index, unadjusted",                         # model labels
               m.fl.1  = "Financial Life Index, fully adjusted",
               m.inc.0 = "Income quintile, unadjusted",
               m.inc.1 = "Income quintile, fully adjusted")
fmt_p <- function(p) ifelse(p < 0.001, "< 0.001", sprintf("%.3f", p))   # p-values: "< 0.001" or 3 decimals


# ---- 2. CONVERGENCE  --------------------------------------------------------
# condHess < ~1e5, max_grad close to 0 relative to N, rel_max < 0.001.
conv <- read.csv("final_models_check.csv") %>%
  select(model, n_people, condHess, max_grad, rel_max, worst_par, optimiser, converged)
print(conv, digits = 3)


# ---- 3. PROPORTIONAL ODDS: BRANT TEST ---------------------------------------
# brant() needs a single-level polr() model: no random effects. Fitted
# unweighted, because brant()'s internal binary logits ignore weights anyway.
# With N ~ 80,000 almost every term will be "significant": report chi2 and
# read it together with the cut-wise plots (08.1 Section 8).
brant_one <- function(data, y) {
  f <- as.formula(paste(y, "~", paste(c(x_iwise, x_indiv, x_ctry), collapse = " + ")))
  p <- MASS::polr(f, data = data, Hess = TRUE)             # single-level ordinal logit
  invisible(capture.output(b <- brant::brant(p)))          # Brant test; silence its printout
  as_tibble(b, rownames = "term") %>%                      # rows: Omnibus + one per term
    mutate(outcome = y, .before = 1)                       # columns: X2, df, probability
}
brant_res <- bind_rows(brant_one(d.fl, "FLI_3item"),
                       brant_one(d.inc, "INCOME_5"))
print(as.data.frame(brant_res), digits = 3)
brant_res %>% filter(term %in% c("Omnibus", x_iwise))     # the two lines for the text

# Complementary check, if 08.1 Section 8 has been run
po_cut <- if (file.exists("po_check_summary.csv")) read.csv("po_check_summary.csv") else NULL
if (!is.null(po_cut)) print(filter(po_cut, term == x_iwise), digits = 3)


# ---- 4. FITS FOR LINEARITY (3) AND STABILITY (4): LOAD OR FIT ---------------
spline_term <- "ns(iwisescore, df = 3)"                    # 3 df: linear is nested (LR test, 2 df)

diag_specs <- list(
  # Linearity: fixed IWISE term as spline; random slope stays on linear IWISE (as in m.*.1)
  spl.fl.1  = modifyList(specs$m.fl.1,  list(rhs = sub("^iwisescore$", spline_term, specs$m.fl.1$rhs),
                                             method = "nlminb", ref = "m.fl.1")),
  spl.inc.1 = modifyList(specs$m.inc.1, list(rhs = sub("^iwisescore$", spline_term, specs$m.inc.1$rhs),
                                             method = "nlminb", ref = "m.inc.1")),
  # Stability: identical models, other optimiser (m.inc.0 has no random slope)
  chk.fl.0  = c(specs$m.fl.0,  method = "ucminf", ref = "m.fl.0"),
  chk.fl.1  = c(specs$m.fl.1,  method = "ucminf", ref = "m.fl.1"),
  chk.inc.1 = c(specs$m.inc.1, method = "ucminf", ref = "m.inc.1")
)

# Candidate fits from older scripts (used only if they match, see same_fit)
try_old <- function(file, path) {                          # one model out of an older .rds; NULL if absent
  if (!file.exists(file)) return(NULL)
  x <- readRDS(file)
  for (p in path) { x <- x[[p]]; if (is.null(x)) return(NULL) }
  x
}
old <- list(spl.fl.1  = try_old("iwise_shape.rds",        c("shape.fl",  "m.spline")),
            spl.inc.1 = try_old("iwise_shape.rds",        c("shape.inc", "m.spline")),
            chk.fl.1  = try_old("models_slope_check.rds", "m.fl.1.rs.chk"),
            chk.inc.1 = try_old("models_slope_check.rds", "m.inc.1.rs.chk"))

same_fit <- function(m, s) {                               # same formula + same sum of weights?
  !is.null(m) && !inherits(m, "error") &&
    identical(deparse1(m$formula), deparse1(make_formula(s))) &&
    isTRUE(all.equal(nobs(m), sum(datasets[[s$data]]$w_fit)))
}

diag <- list()
for (nm in names(diag_specs)) {                            # 1st: this script's own saved fit; 2nd: older file
  for (m in list(try_old(paste0("diag_", nm, ".rds"), character(0)), old[[nm]])) {
    if (same_fit(m, diag_specs[[nm]])) { diag[[nm]] <- m; break }
  }
}
cat("Loaded:", names(diag), "\nTo fit:", setdiff(names(diag_specs), names(diag)), "\n")

fit_diag <- function(s, name, datasets, ctrl) {           # as fit_one() in 08.1, optimiser from the spec
  t0 <- Sys.time()
  m  <- tryCatch(
    clmm(make_formula(s), data = datasets[[s$data]], weights = w_fit, link = "logit",
         Hess = TRUE, nAGQ = 1,
         control = if (s$method == "ucminf") clmm.control(method = "ucminf") else ctrl),
    error = function(e) e)
  attr(m, "runtime_min") <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  saveRDS(m, paste0("diag_", name, ".rds"))                # saved straight away
  cat(format(Sys.time(), "%H:%M"), name, "done after", round(attr(m, "runtime_min")), "min",
      if (inherits(m, "error")) paste("- ERROR:", conditionMessage(m)) else "", "\n",
      file = "fit_log.txt", append = TRUE)
  m
}

todo <- diag_specs[setdiff(names(diag_specs), names(diag))]
if (length(todo) > 0) {                                    # one model per core; watch RAM
  plan(multisession, workers = min(length(todo), 3))
  new <- future_imap(todo, fit_diag, datasets = datasets, ctrl = ctrl,
                     .options = furrr_options(seed = TRUE,
                                              packages = c("ordinal", "splines", "ucminf")))
  plan(sequential)
  diag <- c(diag, new)
}
failed <- names(diag)[sapply(diag, inherits, "error")]
if (length(failed)) warning("Failed fits: ", paste(failed, collapse = ", "))


# ---- 5. LINEARITY: SPLINE VS LINEAR -----------------------------------------
# With this N the p-value is almost always small: judge by the plot and by
# max_dev_OR (largest gap curve vs line, as OR) against OR_0_to_36.
spline_eval <- function(m.s, m.lin, data, y) {
  lr  <- 2 * as.numeric(logLik(m.s) - logLik(m.lin))      # LR test by hand (same rows, weights)
  x   <- seq(0, 36, length.out = 100)                      # IWISE range
  b   <- m.lin$beta[[x_iwise]]                             # linear slope
  bn  <- grep("ns(iwisescore", names(m.s$beta), fixed = TRUE, value = TRUE)
  B   <- ns(data$iwisescore, df = 3)                       # same basis as in the model
  X   <- sweep(predict(B, x), 2, predict(B, 0))            # relative to IWISE = 0
  fit <- drop(X %*% m.s$beta[bn])                          # spline: log-OR vs IWISE = 0
  se  <- sqrt(rowSums((X %*% vcov(m.s)[bn, bn]) * X))      # its standard error

  tab <- tibble(outcome = y, LR = lr, df = 2,
                p          = pchisq(lr, 2, lower.tail = FALSE),
                dAIC       = AIC(m.s) - AIC(m.lin),        # < 0 = spline fits better
                max_dev_OR = exp(max(abs(fit - b * x))),   # largest gap, as OR
                OR_0_to_36 = exp(b * 36))                  # total linear effect, for scale

  curve <- tibble(outcome = y, x = x,                      # curves for Figure A1 (one row per IWISE value)
                  spline = fit, lo = fit - 1.96 * se, hi = fit + 1.96 * se,   # spline with 95% CI (log-OR)
                  linear = b * x)                          # linear fit (log-OR)
  list(table = tab, curve = curve)                         # table row + curve data
}
lin_fl  <- spline_eval(diag$spl.fl.1,  fits$m.fl.1,  d.fl,  "FLI_3item")
lin_inc <- spline_eval(diag$spl.inc.1, fits$m.inc.1, d.inc, "INCOME_5")
lin_res <- bind_rows(lin_fl$table, lin_inc$table)
print(as.data.frame(lin_res), digits = 3)


# ---- 6. STABILITY: NLMINB VS UCMINF -----------------------------------------
# Stable: logLik_diff ~ 0 (< 0.1), max_beta_diff and max_sd_diff < ~0.001.
# logLik_diff clearly > 0: ucminf found a better maximum -> use that fit.
cmp_fits <- function(m1, m2) {
  sd1 <- attr(VarCorr(m1)[[1]], "stddev"); sd2 <- attr(VarCorr(m2)[[1]], "stddev")
  tibble(logLik_diff    = as.numeric(logLik(m2) - logLik(m1)),
         max_beta_diff  = max(abs(m1$beta - m2$beta)),             # all fixed effects
         iwise_OR_nlminb = exp(m1$beta[[x_iwise]]),
         iwise_OR_ucminf = exp(m2$beta[[x_iwise]]),
         max_sd_diff    = max(abs(sd1 - sd2)),                     # random-effect SDs
         condHess_ucminf = summary(m2)$condHess,
         max_grad_ucminf = max(abs(m2$gradient)))
}
stab_res <- bind_rows(lapply(c("chk.fl.0", "chk.fl.1", "chk.inc.1"), function(nm)
  cmp_fits(fits[[diag_specs[[nm]]$ref]], diag[[nm]]) %>%
    mutate(model = diag_specs[[nm]]$ref, .before = 1)))
print(as.data.frame(stab_res), digits = 4)


# ---- 7. RANDOM FOREST (from 08_rf_comparison.R) -----------------------------
# CHECK before reporting: the RF script must use the FINAL covariates (no WGI,
# no iwise_mean), w_fit-equivalent weights, and re_cv = re_slope. If not,
# rerun 08_rf_comparison.R first.
rf_tab <- NULL
if (file.exists("rf_cv_results.rds")) {
  rf_tab <- readRDS("rf_cv_results.rds") %>%
    group_by(outcome, cv, model) %>%
    summarise(rps = mean(rps), .groups = "drop") %>%
    group_by(outcome, cv) %>%
    mutate(rpss      = 1 - rps / rps[model == "null"],            # skill vs null model
           d_rps_clmm_rf = rps[model == "clmm"] - rps[model == "rf"]) %>%  # > 0 = RF better
    ungroup()
  print(as.data.frame(rf_tab), digits = 4)
}
if (file.exists("rf_importance.rds")) {
  imp <- readRDS("rf_importance.rds")
  if (any(grepl("wgi|iwise_mean", imp$term)))               # outdated predictor set
    warning("RF was fitted with WGI or iwise_mean: rerun 08_rf_comparison.R with the final covariates.")
  print(filter(imp, term == x_iwise))                      # IWISE rank in the forest
}


# ---- 8. SAVE ----------------------------------------------------------------
diag_summary <- list(convergence = conv, brant = brant_res, po_cuts = po_cut,
                     linearity = lin_res, stability = stab_res, rf = rf_tab)
saveRDS(diag_summary, "diagnostics_summary.rds")
write.csv(brant_res, "diag_brant.csv",     row.names = FALSE)
write.csv(lin_res,   "diag_linearity.csv", row.names = FALSE)
write.csv(stab_res,  "diag_stability.csv", row.names = FALSE)
if (!is.null(rf_tab)) write.csv(rf_tab, "diag_rf.csv", row.names = FALSE)


# ---- 9. APPENDIX FIGURES ----------------------------------------------------

# ---- 9.1 Figure A1: spline vs linear IWISE ----------------------------------
# OR relative to IWISE = 0 on a log scale, so it reads like the main results.
curves <- bind_rows(lin_fl$curve, lin_inc$curve) %>%       # both outcomes in one table
  mutate(outcome = factor(lab_out[outcome], levels = lab_out))   # facet titles, FLI first

pA1 <- ggplot(curves, aes(x)) +                            # x = IWISE score
  geom_hline(yintercept = 1, linetype = "dashed", colour = "grey40") +   # OR = 1 (same odds as IWISE 0)
  geom_ribbon(aes(ymin = exp(lo), ymax = exp(hi)),         # 95% CI of the spline
              fill = col_spline, alpha = 0.15) +
  geom_line(aes(y = exp(spline), colour = "Natural spline (3 df)"), linewidth = 0.9) +   # spline curve
  geom_line(aes(y = exp(linear), colour = "Linear"),       # linear fit of the final model
            linewidth = 0.9, linetype = "longdash") +
  scale_colour_manual(values = c("Natural spline (3 df)" = col_spline, "Linear" = col_lin)) +   # Archambault colours
  scale_x_continuous(breaks = seq(0, 36, 6), expand = c(0.01, 0)) +   # IWISE ticks every 6 points
  scale_y_log10() +                                        # log scale for ORs
  facet_wrap(~ outcome) +                                  # FLI and income side by side
  labs(x = "IWISE score", y = "Odds ratio relative to IWISE = 0 (log scale)", colour = NULL)
pA1                                                        # show the figure
save_fig("Appendix_spline_iwise.png", pA1, width = 6.3, height = 3, scale = 1.5)   # page width

# ---- 9.2 Figure A2: proportional odds, IWISE per cut-point ------------------
# Only if 08.1 Section 8 saved po_cuts.rds. Points: binary glmer model per
# cut-point (outcome above category k). Line: the clmm estimate (one value
# for all cut-points). Flat points around the line = proportional odds hold.
if (file.exists("po_cuts.rds")) {
  po_iw <- readRDS("po_cuts.rds") %>%                      # per model x cut-point x term
    filter(is.na(error), term == x_iwise) %>%              # IWISE rows of the successful fits
    mutate(OR = exp(est), lo = exp(est - 1.96 * se), hi = exp(est + 1.96 * se),   # OR with Wald 95% CI
           OR_clmm = exp(sapply(model, function(nm) fits[[nm]]$beta[[x_iwise]])),  # clmm estimate per model
           y = ifelse(grepl("^m\\.fl", model), "FLI_3item", "INCOME_5"),           # outcome of the model
           cut_lab = ifelse(y == "FLI_3item",                                      # cut-point labels:
                            paste(">", levels(d.fl$FLI_3item)[cut]),               # FLI: "> 0", "> 25", ...
                            paste0("> Q", cut)),                                   # income: "> Q1", "> Q2", ...
           outcome = factor(lab_out[y], levels = lab_out))  # facet titles

  pA2 <- ggplot(po_iw, aes(cut_lab, OR)) +                 # x = cut-point, y = IWISE OR
    geom_hline(aes(yintercept = OR_clmm, colour = "Ordinal model (clmm)"),   # one estimate for all cuts
               linetype = "longdash", linewidth = 0.8) +
    geom_linerange(aes(ymin = lo, ymax = hi, colour = "Binary model per cut-point"),   # 95% CI per cut
                   linewidth = 0.7) +
    geom_point(aes(colour = "Binary model per cut-point"), size = 2.4) +   # OR per cut
    scale_colour_manual(values = c("Binary model per cut-point" = col_spline,
                                   "Ordinal model (clmm)"       = col_lin)) +
    facet_wrap(~ outcome, scales = "free_x") +             # own cut-points per outcome
    labs(x = "Cut-point of the outcome", y = "IWISE OR per point, 95% CI", colour = NULL)
  pA2                                                      # show the figure
  save_fig("Appendix_proporional_odds_iwise.png", pA2, width = 6.3, height = 3, scale = 1.5)   # page width
}


# ---- 10. APPENDIX TABLES (WORD) ---------------------------------------------
# One Word file with all tables, APA style as Tables 6 and 7: bold number,
# italic title, lines above and below the header and below the table, note.
ine_b <- fp_border(color = "black", width = 1)            # border for the three APA lines

apa_ft <- function(df, widths = NULL) {                    # data frame (all columns as text) -> APA flextable
  if (is.null(widths))                                     # default widths in inches (6.3 = page text width):
    widths <- c(2.1, rep((6.3 - 2.1) / (ncol(df) - 1), ncol(df) - 1))   # wide label column, rest split equally
  flextable(df) %>%
    font(fontname = font_tab, part = "all") %>%            # table font
    fontsize(size = 10, part = "all") %>%                  # 10 pt, as Tables 6 and 7
    bold(part = "header") %>%                              # bold column names
    border_remove() %>%                                    # no grid lines
    hline_top(border = line_b, part = "header") %>%        # line above the header
    hline_bottom(border = line_b, part = "header") %>%     # line below the header
    hline_bottom(border = line_b, part = "body") %>%       # line below the table
    align(j = -1, align = "center", part = "all") %>%      # numbers centred, first column left
    padding(padding.top = 2, padding.bottom = 2, part = "all") %>%   # compact rows
    width(width = widths) %>%                              # column widths; long headers wrap, font stays 10 pt
    set_table_properties(layout = "fixed")                 # keep these widths in Word
}

txt <- function(x, ...) fpar(ftext(x, fp_text(font.family = font_tab, font.size = 11, ...)))   # one formatted paragraph

add_table <- function(doc, number, title, df, note, widths = NULL) {   # adds number, title, table and note
  doc %>%
    body_add_fpar(txt(paste("Table", number), bold = TRUE)) %>%   # "Table A1" in bold
    body_add_fpar(txt(title, italic = TRUE)) %>%           # italic title
    body_add_flextable(apa_ft(df, widths), align = "left") %>%   # the table
    body_add_fpar(fpar(ftext("Note. ", fp_text(font.family = font_tab, font.size = 9, italic = TRUE)),
                       ftext(note,     fp_text(font.family = font_tab, font.size = 9)))) %>%   # note under the table
    body_add_par("")                                       # empty line before the next table
}

# Table A1: convergence
tA1 <- conv %>%
  transmute(Model                 = lab_model[model],                          # readable model name
            N                     = format(n_people, big.mark = ","),          # respondents
            `Condition number`    = format(round(condHess), big.mark = ","),   # condition number of the Hessian
            `Max. |gradient|`     = sprintf("%.3f", max_grad),                 # largest absolute gradient
            `Max. relative step`  = formatC(rel_max, format = "e", digits = 1),  # rel_max
            `Optimiser message`   = optimiser)                                 # nlminb message

# Table A2: proportional odds (Brant test): omnibus and IWISE rows per outcome
tA2 <- brant_res %>%
  filter(term %in% c("Omnibus", x_iwise)) %>%              # the two rows reported in the text
  transmute(Outcome = lab_out[outcome],                    # outcome name
            Test    = ifelse(term == "Omnibus", "All predictors (omnibus)", "IWISE score"),
            "\u03c7\u00b2" = sprintf("%.1f", X2),          # chi-square statistic (\u codes: safe in any encoding)
            df      = as.character(df),                    # degrees of freedom
            p       = fmt_p(probability))                  # p-value

tA2
# Table A3: linearity
tA3 <- lin_res %>%
  transmute(Outcome                           = lab_out[outcome],
            "LR \u03c7\u00b2"                  = sprintf("%.1f", LR),            # likelihood ratio statistic
            df                                = as.character(df),               # 2 = extra spline parameters
            p                                 = fmt_p(p),
            "\u0394AIC"                        = sprintf("%.1f", dAIC),          # < 0 = spline fits better
            `Largest deviation (OR)`          = sprintf("%.2f", max_dev_OR),    # spline vs. line
            "OR across IWISE 0\u201336 (linear)" = sprintf("%.2f", OR_0_to_36))  # total linear effect

tA3

# Table A4: optimiser stability
tA4 <- stab_res %>%
  transmute(Model                         = lab_model[model],
            `IWISE OR (nlminb)`           = sprintf("%.4f", iwise_OR_nlminb),   # final models
            `IWISE OR (ucminf)`           = sprintf("%.4f", iwise_OR_ucminf),   # refit
            "\u0394logLik (ucminf \u2212 nlminb)" = sprintf("%.2f", logLik_diff), # < 0 = nlminb fit is better
            `Max. fixed-effect difference` = sprintf("%.3f", max_beta_diff),    # log-odds scale
            `Max. random-effect SD difference` = sprintf("%.3f", max_sd_diff))
tA4
doc <- read_docx() %>%                                     # new Word document
  add_table("A1", "Convergence of the final models", tA1,
            paste("Condition number = ratio of the largest to the smallest eigenvalue of the Hessian;",
                  "max. relative step = largest remaining Newton step relative to the standard error",
                  "of the parameter. All models were fitted with nlminb (Laplace approximation).")) %>%
  add_table("A2", "Brant test of the proportional odds assumption", tA2,
            paste("Single-level, unweighted proportional odds models (MASS::polr) with the covariates",
                  "of the fully adjusted models. With large samples, small departures are statistically",
                  "significant; see the cut-point-specific estimates (Figure A2)."),
            widths = c(1.7, 1.9, 0.9, 0.8, 1.0)) %>%           # two text columns: Outcome and Test
  add_table("A3", "Linearity of the IWISE association: natural spline vs. linear term", tA3,
            paste("Fully adjusted models with the linear IWISE term replaced by a natural cubic spline",
                  "(3 df). LR = likelihood ratio test against the linear model; \u0394AIC < 0 favours the spline.",
                  "Largest deviation = largest difference between spline and linear fit, expressed as an OR.")) %>%
  add_table("A4", "Stability of the estimates across optimisers", tA4,
            paste("Random-slope models refitted with ucminf instead of nlminb. Differences in fixed effects",
                  "on the log-odds scale; \u0394logLik < 0 indicates a better optimum for the reported (nlminb) fits."))

if (!is.null(rf_tab)) {                                    # Table A5 only if the random forest results exist
  tA5 <- rf_tab %>%
    transmute(Outcome = lab_out[outcome], `Cross-validation` = cv, Model = model,
              RPS  = sprintf("%.4f", rps),                 # ranked probability score (lower = better)
              RPSS = sprintf("%.3f", rpss))                # skill vs. null model (higher = better)
  doc <- add_table(doc, "A5", "Predictive performance: ordinal mixed model vs. random forest", tA5,
                   "RPS = ranked probability score (lower = better); RPSS = skill score relative to the null model.")
}

print(doc, target = "tables/appendix_diagnostics.docx")    # save the Word file