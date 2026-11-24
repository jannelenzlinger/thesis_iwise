# =============================================================================
# 08.3_final_interactions.R
#   Effect modification of the CONTINUOUS IWISE association (adjusted M1)
#   Predictor: iwisescore (continuous)   Outcomes: FLI_3item, INCOME_5
#   Modifiers: gender (female), age group (age_gp_profile), employment,
#              urbanicity (urban_imp)
#
#   Step A  ONE AT A TIME (primary): M1 + iwisescore:X, one model per X.
#           Each model answers one pre-specified question: "does the IWISE
#           association differ by X?" (effect modification, Knol &
#           VanderWeele 2012). The 4 modifiers are pre-specified, so p-values
#           are NOT adjusted for multiple testing (Rothman 1990); results are
#           interpreted by effect sizes and 95% CIs.
#   Step B  ALL TOGETHER (sensitivity): M1 + all four interactions.
#           First a global ("chunk") LR test of all interaction terms
#           (Harrell, RMS). Then each block adjusted for the others: an
#           included interaction can absorb an omitted one when modifiers
#           are correlated, e.g. age and employment (Beiser-McGrath &
#           Beiser-McGrath 2020).
#   Report  Ratio of ORs (interaction terms) AND the IWISE OR within each
#           modifier group, with 95% CIs (Knol & VanderWeele 2012).
#           All ORs are per 1-point increase in the IWISE score (0-36).
#
#   Model:  clmm, logit link, weights = w_fit,
#           random intercept + random IWISE slope per country(-wave):
#           (1 + iwisescore | country_year).
#           M1 = rhs_ctx WITHOUT wgi_ge_sc_c (removed in Section 3).
#           The base model M1 is fitted here with the same data, weights and
#           random part, so every interaction model is nested in it.
#           SLOW: 6 random-slope fits per outcome (12 in total).
#   Notes:  - ORs are conditional on the random effects (a "typical"
#             country-wave), not population-averaged.
#           - With weights, logLik is a weighted pseudo-likelihood, so LR and
#             Wald p-values are approximate (model-based, not design-based;
#             Lumley & Scott 2014). Report this in the methods.
#   Saves:  models_cont_interactions.rds (m.fl.int, m.inc.int, spec.int)
#           interaction_results_cont.rds
#           figures/interactions_iwise_cont.png
# =============================================================================



# ---- 0. PACKAGES ------------------------------------------------------------
library(tidyverse)   # dplyr, tidyr, purrr, stringr, ggplot2: data handling and plots
library(ordinal)     # clmm(): cumulative link mixed models for ordinal outcomes


# ---- 1. DATA ----------------------------------------------------------------
# Loads every object saved in the prepared file (d.fl, d.inc, v.cluster, rhs_ctx, ...)
# directly into the workspace.
list2env(readRDS("data/iwise_data_prepared.rds"), envir = globalenv())

prep <- function(data, y) {                                  # builds one analysis dataset for outcome y
  data %>%
    filter(cc) %>%                                           # keep complete cases only (cc = TRUE/FALSE flag)
    mutate(.id          = row_number(),                      # row id (not used later in this script)
           country_year = factor(.data[[v.cluster]]),        # cluster variable as factor, for the random part
           "{y}" := factor(.data[[y]], ordered = TRUE))      # outcome as ordered factor (required by clmm)
}

d.fl.cc  <- prep(d.fl,  "FLI_3item")                         # FLI analysis sample
d.inc.cc <- prep(d.inc, "INCOME_5")                          # income-quintile analysis sample
d.list   <- list(FLI = d.fl.cc, INC = d.inc.cc)              # both samples, for checks below

# Random part: random intercept + random IWISE slope per country-wave
# (correlated). Modifiers are individual-level, so they get no random slope.
re <- "(1 + iwisescore | country_year)"                      # random-effects term as text, pasted into formulas


# ---- 2. HELPERS -------------------------------------------------------------
make_f <- function(y, rhs, re) as.formula(paste(y, "~", rhs, "+", re))   # text -> formula "y ~ fixed + random"

# Optimiser settings, same as the final models. Outer loop (nlminb, all
# parameters): iter.max = max. steps, eval.max = max. likelihood evaluations
# (defaults 150 / 200 are too low). Inner loop (random effects per
# country_year): maxIter = max. Newton steps, maxLineIter = max. step halvings
# (defaults 50 / 50).
ctrl <- clmm.control(method = "nlminb", maxIter = 200, maxLineIter = 200,
                     iter.max = 1000, eval.max = 2000)

fit_clmm <- function(data, y, rhs, re) {                     # fits one weighted ordinal mixed model
  clmm(make_f(y, rhs, re), data = data, weights = w_fit,     # w_fit = weight column in the data
       link = "logit", Hess = TRUE, nAGQ = 1,                # logit = proportional odds; Hess = needed for SEs;
       control = ctrl)                                       # nAGQ = 1 = Laplace (random slopes); raised limits
}

tidy_or <- function(m, label) {                              # fixed effects of one model as a tidy OR table
  co <- summary(m)$coefficients[names(m$beta), , drop = FALSE]   # coefficient rows for fixed effects (no thresholds)
  tibble(model = label, term = rownames(co),                 # model label and term name
         b = co[, 1], se = co[, 2], OR = exp(b),             # log-OR, its SE, OR (per 1 point for iwisescore terms)
         lo = exp(b - 1.96 * se), hi = exp(b + 1.96 * se), p = co[, 4])  # Wald 95% CI and p-value
}

load_models <- function(file) {                              # loads saved models into the workspace
  obj <- readRDS(file)                                       # named list of saved objects
  list2env(obj, envir = globalenv())                         # each element becomes an object (m.fl.int, m.inc.int, spec.int)
  message("Loaded from ", file, ": ", paste(names(obj), collapse = ", "))   # report what was loaded
  invisible(names(obj))                                      # return the names without printing
}

# Convergence check, same criterion as the final models:
# rel = |Newton step| / SE per parameter. Converged: rel_max < 0.001 AND the
# optimiser message says "relative convergence" or "X-convergence".
fit_quality <- function(m, name) {                           # convergence diagnostics of one model
  H  <- m$Hessian; gr <- m$gradient                          # Hessian and gradient at the solution
  rel <- tryCatch(abs(solve(H, gr)) / sqrt(diag(solve(H))),  # relative gradient per parameter
                  error = function(e) NA_real_)              # NA if the Hessian cannot be inverted
  rel_max <- if (all(is.na(rel))) NA_real_ else max(rel, na.rm = TRUE)   # worst parameter
  msg <- if (is.null(m$optRes$message)) NA_character_ else m$optRes$message   # nlminb's stop message
  tibble(model     = name,
         rel_max   = rel_max,                                # < 0.001 = converged
         worst_par = if (all(is.na(rel))) NA_character_ else
                       paste(names(gr)[order(rel, decreasing = TRUE)][1:3], collapse = ", "),   # 3 least converged
         condHess  = suppressWarnings(summary(m)$condHess),  # Hessian condition number; < ~1e5 fine
         max_grad  = max(abs(gr)),                           # absolute gradient (scale-dependent, for info)
         n_na_se   = sum(is.na(suppressWarnings(summary(m))$coefficients[names(m$beta), 2])),   # should be 0
         optimiser = msg,
         converged = isTRUE(rel_max < 0.001) && grepl("convergence", msg) && !grepl("without|false", msg))   # both criteria
}

# Interaction coefficients of iwisescore with one modifier term. R may name
# them "iwisescore:female" or "female:iwisescore", so both parts are
# identified by name, not by position.
int_terms <- function(m, modterm) {
  nm <- names(m$beta)[str_detect(names(m$beta), fixed(":"))]   # all interaction coefficient names
  parts <- str_split(nm, fixed(":"))                         # split each name into its two parts
  tibble(name = nm,                                          # full coefficient name
         iw   = map_lgl(parts, ~ any(.x == "iwisescore")),   # TRUE if one part is iwisescore
         mod  = map_chr(parts, ~ .x[.x != "iwisescore"][1])) %>%   # the other part = modifier level
    filter(iw, !is.na(mod), startsWith(mod, modterm)) %>%    # keep IWISE x this modifier only
    select(-iw)                                              # return name + modifier level
}

# Readable group labels, e.g. "employment = Employed (ref)", "female = 1".
# `mods` = modifier parts of the coefficient names (from int_terms).
group_labels <- function(data, var, modterm, mods) {
  x <- data[[var]]                                           # the modifier variable
  categorical <- !is.numeric(x) || str_detect(modterm, fixed("factor("))   # factor/character/logical, or factor() in formula
  if (categorical) {
    ref  <- levels(factor(x))[1]                             # reference level = first factor level
    lev  <- str_remove(mods, fixed(modterm))                 # level name from coefficient, e.g. "factor(employment)2" -> "2"
  } else {
    ref  <- as.character(min(x, na.rm = TRUE))               # numeric 0/1: reference = lowest value
    lev  <- as.character(max(x, na.rm = TRUE))               # the single other value
  }
  c(paste0(var, " = ", ref, " (ref)"), paste0(var, " = ", lev))   # reference first, then the other groups
}

# IWISE OR (per 1 point) WITHIN each group of the modifier:
#   reference group : exp(b_iwise)
#   other group g   : exp(b_iwise + b_iwise:g), SE from vcov.
# In the all-together model, the other modifiers are at their reference level.
iwise_by_group <- function(m, mod_name, data, label) {
  modterm <- t.mod[[mod_name]]                               # modifier term as written in M1
  b  <- m$beta                                               # fixed-effect estimates
  V  <- vcov(m)[names(b), names(b)]                          # their covariance matrix
  it <- int_terms(m, modterm)                                # interaction terms of this modifier
  labs_g <- group_labels(data, v.mod[[mod_name]], modterm, it$mod)   # readable labels (reference first)
  map2_dfr(c("reference", it$mod), labs_g, function(g, lab) {   # loop: reference group, then each other level
    L <- setNames(numeric(length(b)), names(b))              # contrast vector, all zeros
    L["iwisescore"] <- 1                                     # IWISE main effect = slope in the reference group
    if (g != "reference") L[it$name[it$mod == g]] <- 1       # + interaction term for group g
    est <- sum(L * b)                                        # group-specific log-OR per IWISE point
    se  <- sqrt(drop(t(L) %*% V %*% L))                      # its SE: sqrt(L' V L)
    tibble(model = label, modifier = mod_name, group = lab,  # labels
           OR = exp(est), lo = exp(est - 1.96 * se), hi = exp(est + 1.96 * se))   # OR with 95% CI
  })
}

lr_test <- function(m0, m1) {                              # nested LR test by hand
  lr <- 2 * as.numeric(logLik(m1) - logLik(m0))            # (anova() fails for fit_clmm models)
  df <- length(m1$beta) - length(m0$beta)                  # extra fixed effects only
  c(LR = lr, df = df, p = pchisq(lr, df, lower.tail = FALSE))   # chi-square p-value (approximate with weights)
}

wald_block <- function(m, modterm) {                       # joint Wald test of one interaction
  bn <- int_terms(m, modterm)$name                         # block, inside a larger model
  b  <- m$beta[bn]                                         # estimates of the block
  V  <- vcov(m)[bn, bn, drop = FALSE]                      # their covariance matrix
  W  <- drop(t(b) %*% solve(V) %*% b)                      # Wald statistic b' V^-1 b
  c(W = W, df = length(bn), p = pchisq(W, length(bn), lower.tail = FALSE))   # chi-square test, df = no. of terms
}


# ---- 3. FORMULAS AND MODIFIERS ----------------------------------------------
# rhs_ctx = adjusted M1 right-hand side (from the prepared data), must contain
# the continuous iwisescore.
stopifnot(exists("rhs_ctx"), str_detect(rhs_ctx, "\\biwisescore\\b"))   # stop if M1 missing or has no iwisescore

# Drop wgi_ge_sc_c (government effectiveness) from M1 in this script.
v.drop  <- "wgi_ge_sc_c"                                   # covariate(s) to exclude
rhs_ctx <- str_trim(str_split(rhs_ctx, fixed("+"))[[1]]) %>%   # split M1 into single terms
  discard(~ str_detect(.x, paste0("\\b", v.drop, "\\b", collapse = "|"))) %>%   # remove every term containing it
  paste(collapse = " + ")                                  # rebuild the right-hand side
stopifnot(!str_detect(rhs_ctx, paste0("\\b", v.drop, "\\b", collapse = "|")))   # check: it is gone
rhs_ctx                                                    # print M1 to check

# Each modifier is used exactly as it appears in rhs_ctx (e.g. "female" or
# "factor(employment)"), so main effect and interaction match.
rhs_terms <- str_trim(str_split(rhs_ctx, fixed("+"))[[1]])   # split M1 into single terms
term_of <- function(var) {                                 # finds the M1 term that contains `var`
  hit <- rhs_terms[str_detect(rhs_terms, paste0("\\b", var, "\\b"))]   # terms with var as a whole word
  if (length(hit) != 1) stop(var, " must appear in exactly one term of rhs_ctx (found ", length(hit), ")")   # must be unique
  hit                                                      # return the term exactly as written
}
v.mod <- c(gender = "female", age = "age_gp_profile",          # modifier variables (names = model labels)
           employment = "employment", urbanicity = "urban_imp")
t.mod <- map_chr(v.mod, term_of)                           # matching terms in M1
t.mod                                                      # check the terms

# Age group and employment must be categorical, otherwise their interaction is
# linear (1 df). Checked in both samples; factor, character or factor() in the
# formula are OK.
sapply(d.list, function(d) sapply(v.mod, function(v) class(d[[v]])[1]))   # class of each modifier, per sample
for (m in c("age", "employment")) {                          # the multi-category modifiers
  ok <- map_lgl(d.list, ~ !is.numeric(.x[[v.mod[[m]]]]) ||
                          str_detect(t.mod[[m]], fixed("factor(")))   # TRUE if categorical
  if (!all(ok))
    stop(v.mod[[m]], " is numeric in ", paste(names(ok)[!ok], collapse = ", "),
         " and not wrapped in factor() in rhs_ctx: make it a factor first.")   # stop: a linear interaction would be wrong
}

# Formulas: base + one per modifier + all together
int_of  <- function(mods) paste0("iwisescore:", t.mod[mods], collapse = " + ")   # "iwisescore:term1 + iwisescore:term2 ..."
rhs_int <- c(base = rhs_ctx,                                                     # M1, no interaction
             map_chr(set_names(names(t.mod)), ~ paste(rhs_ctx, "+", int_of(.x))),   # M1 + one interaction each
             all  = paste(rhs_ctx, "+", int_of(names(t.mod))))                   # M1 + all four interactions
rhs_int                                                    # check: 6 formulas


# ---- 4. FIT OR LOAD ---------------------------------------------------------
# 6 models per outcome. Saved after every fit, so an interrupted run resumes.
# The file also stores the specification the models were fitted with
# (spec.int). If the random part, optimiser, sample or weights changed, the
# script stops. If only some formulas changed (e.g. a new modifier was added),
# saved models with an unchanged formula are kept and the others are refitted.
# To force a full refit: delete the .rds file.
f.int <- "models_cont_interactions.rds"                    # cache file for fitted models
spec.now <- list(rhs_int = rhs_int, re = re, ctrl = ctrl,                     # current formulas, random part, optimiser
                 n = map_int(d.list, nrow),                                   # current sample sizes
                 w = map_dbl(d.list, ~ sum(.x$w_fit)))                        # current sum of weights
m.fl.int <- list(); m.inc.int <- list(); spec.int <- NULL  # start empty (ignores old objects in the workspace)

if (file.exists(f.int)) {                                  # cache exists:
  load_models(f.int)                                       #   load models (and spec.int, if saved)
  if (is.null(spec.int)) {                                 #   older cache without a stored specification
    warning("Cache has no stored specification, so it cannot be verified. ",
            "Delete ", f.int, " if formulas or data changed since fitting.")
  } else {
    rest <- c("re", "ctrl", "n", "w")                      #   everything except the formulas
    if (!isTRUE(all.equal(spec.int[rest], spec.now[rest])))
      stop("Saved models do not match the current random part/optimiser/data. Delete ", f.int, " to refit.")
    keep_same <- function(ints, outcome) {                 #   keep models whose formula is unchanged
      ok <- map_lgl(names(ints), ~ identical(spec.int$rhs_int[.x], spec.now$rhs_int[.x]))
      if (any(!ok)) message(outcome, ": formula changed, refitting ", paste(names(ints)[!ok], collapse = ", "))
      ints[ok]
    }
    m.fl.int  <- keep_same(m.fl.int,  "FLI")
    m.inc.int <- keep_same(m.inc.int, "Income")
  }
}

for (nm in names(rhs_int)) {                               # loop over the 6 specifications
  if (is.null(m.fl.int[[nm]])) {                           # fit FLI model only if missing
    message("FLI: ", nm);    m.fl.int[[nm]]  <- fit_clmm(d.fl.cc,  "FLI_3item", rhs_int[[nm]], re)
  }
  if (is.null(m.inc.int[[nm]])) {                          # fit income model only if missing
    message("Income: ", nm); m.inc.int[[nm]] <- fit_clmm(d.inc.cc, "INCOME_5",  rhs_int[[nm]], re)
  }
  tryCatch(saveRDS(list(m.fl.int = m.fl.int, m.inc.int = m.inc.int, spec.int = spec.now), f.int),
           error = function(e) warning("Save failed after '", nm, "': ", conditionMessage(e)))   # keep fitting even if saving fails
}


# Fit quality: every model should have converged = TRUE
conv <- bind_rows(FLI = imap_dfr(m.fl.int,  fit_quality),  # diagnostics, FLI models
                  INC = imap_dfr(m.inc.int, fit_quality),  # diagnostics, income models
                  .id = "outcome")
print(as.data.frame(conv), digits = 4)                     # one row per model
if (!all(conv$converged)) warning("Not all models converged: check `conv` before using the results.")

# Random intercept and slope variances (and their correlation) per outcome
 map(list(FLI = m.fl.int$base, INC = m.inc.int$base), ~ VarCorr(.x))   # random-effect SDs + correlation, base models


# ---- 5. STEP A: ONE AT A TIME (PRIMARY) -------------------------------------
# LR test of each interaction block vs the base model (unadjusted p-values).
# The "all" row is the global test of Step B (Section 6a).
# With N ~ 80,000 small p-values are expected: judge the size of the ORs
# within groups (Section 7), not the p-value alone.
lr_tab <- function(ints, outcome) {                        # LR table for one outcome
  imap_dfr(ints[names(ints) != "base"], function(m, nm) {  # each interaction model vs base
    r <- lr_test(ints$base, m)                             # LR test
    tibble(outcome = outcome, model = nm, LR = r[["LR"]], df = r[["df"]], p = r[["p"]])   # one row per model
  })
}
lr.int <- bind_rows(lr_tab(m.fl.int, "FLI"), lr_tab(m.inc.int, "INC"))   # both outcomes in one table
lr.int                                                     # print


# ---- 6. STEP B: ALL TOGETHER (SENSITIVITY) ----------------------------------
# 6a. Global chunk test = the "all" row of lr.int (all interaction terms at once).
lr.int %>% filter(model == "all")                          # global test, both outcomes

# 6b. Each block within the all-together model (adjusted for the others)
round(sapply(t.mod, function(tm) wald_block(m.fl.int$all,  tm)), 4)   # FLI
round(sapply(t.mod, function(tm) wald_block(m.inc.int$all, tm)), 4)   # income

# 6c. Do the ratio of ORs change between one-at-a-time and all-together?
#     Large changes = the modifications overlap (e.g. gender vs employment).
int_or <- function(ints, outcome) {                        # ratio-of-OR table for one outcome
  imap_dfr(ints[names(ints) != "base"], ~ tidy_or(.x, .y)) %>%   # fixed effects of all interaction models
    filter(str_detect(term, fixed(":")), str_detect(term, "iwisescore")) %>%   # keep IWISE interactions only
    mutate(outcome = outcome,                              # outcome label
           approach = if_else(model == "all", "all together", "one at a time"))   # which approach
}
ror <- bind_rows(int_or(m.fl.int, "FLI"), int_or(m.inc.int, "INC"))   # both outcomes
ror %>%                                                     # ratio of ORs, side by side
  select(outcome, term, approach, OR) %>%                  # columns needed
  pivot_wider(names_from = approach, values_from = OR) %>% # one column per approach
  mutate(change_pct = 100 * (`all together` / `one at a time` - 1)) %>%   # % change when adjusting for other interactions
  print(n = Inf)                                           # print all rows


# ---- 7. IWISE ORs WITHIN MODIFIER GROUPS ------------------------------------
# Main output for the paper (Knol & VanderWeele 2012): the IWISE OR within
# each group, plus the ratio of ORs (ror above).
mods <- names(t.mod)                                       # "gender", "age", "employment", "urbanicity"
strat <- bind_rows(
  map_dfr(mods, ~ iwise_by_group(m.fl.int[[.x]],  .x, d.fl.cc,  "FLI, one at a time")),   # FLI, each modifier from its own model
  map_dfr(mods, ~ iwise_by_group(m.inc.int[[.x]], .x, d.inc.cc, "INC, one at a time")),   # income, same
  map_dfr(mods, ~ iwise_by_group(m.fl.int$all,    .x, d.fl.cc,  "FLI, all together")),    # FLI, all from the joint model
  map_dfr(mods, ~ iwise_by_group(m.inc.int$all,   .x, d.inc.cc, "INC, all together")))    # income, same
strat %>% print(n = Inf)                                   # print all rows

saveRDS(list(lr.int = lr.int, ror = ror, strat = strat), "interaction_results_cont.rds")   # save result tables

# ---- 7b. FIGURE: IWISE OR WITHIN MODIFIER GROUPS ----------------------------
# Same style as Figure S1 (08.4): one row per group, lavender stripes,
# black points and CIs, OR value on the right, FLI and income side by side.

# Settings as in 08.4 (skip if they are already defined in this session)
font       <- "Times New Roman"                                # same font as 08.2 / 08.4
col_purple <- "#381a61"                                        # dark purple of the Archambault scheme
col_stripe <- colorRampPalette(c("white", col_purple))(100)[12]   # very light lavender stripes (higher number = stronger)
# col_stripe <- "#EEF1FA"                                      # back to the light blue: remove the # here, delete the line above
theme_set(theme_minimal(base_size = 12, base_family = font) +  # same base theme as 08.4
            theme(panel.grid  = element_blank(),
                  plot.title  = element_text(colour = "black", face = "bold", size = 14),
                  axis.title  = element_text(colour = "grey30", size = 10),
                  strip.text  = element_text(colour = "black", face = "bold", size = 13, hjust = 0),
                  axis.text.y = element_text(size = 11, colour = "grey15"),
                  axis.line.x = element_line(colour = "grey70"),
                  panel.spacing = unit(1.5, "lines"),
                  plot.caption  = element_text(hjust = 0, size = 9, colour = "grey30")))
save_fig <- function(file, plot, width, height, scale = 1) {   # 600 dpi PNG with ragg, as in 08.4
  ggsave(file.path("figures", file), plot, width = width, height = height, scale = scale,
         dpi = 600, bg = "white", device = ragg::agg_png)
}
x_room <- function(lo, hi, share) {                            # as in 08.4: CIs use `share` of the width
  r <- log(c(min(lo, 1), max(hi, 1)))                          # data range on the log scale, always incl. OR = 1
  exp(c(r[1] - 0.02 * diff(r), r[1] + diff(r) / share))        # small margin left, text space right
}

# Rows: a heading per modifier, then its groups (indented), top to bottom
mod_lab <- c(gender = "Gender", age = "Age group", employment = "Employment", urbanicity = "Urbanicity")
grp <- strat %>%
  filter(str_detect(model, "one at a time")) %>%               # primary results only
  mutate(out   = if_else(str_starts(model, "FLI"), "Financial Life Index", "Income quintile"),
         label = paste0("    ", str_remove(group, "^.* = ") %>%       # "female = Male (ref)" -> "    Male (ref.)"
                                str_replace("\\(ref\\)", "(ref.)")))

row_order <- grp %>%                                           # headings + groups in table order
  distinct(modifier, label) %>%
  group_by(modifier) %>%
  group_modify(~ add_row(.x, label = mod_lab[[.y$modifier]], .before = 1)) %>%   # heading first
  ungroup() %>%
  mutate(modifier = factor(modifier, levels = names(mod_lab))) %>%
  arrange(modifier)
grp <- mutate(grp, label = factor(label, levels = rev(row_order$label)))   # first row on top

stripe_rows <- seq(nrow(row_order), 1, by = -2)                # every second row, from the top (as Figure S1)

x_lim <- x_room(grp$lo, grp$hi, 0.85)                          # CIs in the left 85%, values on the right

p.strat <- ggplot(grp, aes(OR, label)) +                       # x = OR, y = group
  geom_blank() +                                               # sets up the axes before the stripes
  annotate("rect", xmin = 1e-3, xmax = 1e3,                    # alternating row stripes (as Figure S1)
           ymin = stripe_rows - 0.5, ymax = stripe_rows + 0.5, fill = col_stripe) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +   # no association
  geom_linerange(aes(xmin = lo, xmax = hi), colour = "black", linewidth = 0.6) +   # 95% CI
  geom_point(size = 2.4, colour = "black") +                   # OR
  geom_text(aes(x = Inf, label = sprintf("%.3f", OR)),         # OR value on the right
            hjust = 1.2, size = 3.6, family = font) +
  scale_x_log10(breaks = scales::breaks_pretty(n = 4)) +       # log scale, a few readable ticks
  scale_y_discrete(drop = FALSE) +                             # keep the heading rows (no data)
  coord_cartesian(xlim = x_lim) +                              # fixed range, values fit on the right
  facet_wrap(~ out) +                                          # FLI and income side by side
  labs(x = "IWISE odds ratio per 1-point increase, log scale, 95% CI", y = NULL) +
  theme(axis.text.y = element_text(hjust = 0))                 # left-aligned, so groups are indented
p.strat                                                        # show the figure
dir.create("figures", showWarnings = FALSE)                    # create figures folder if missing
save_fig("interactions_iwise_cont.png", p.strat, width = 6.3, height = 5.4, scale = 1.6)   # page width; taller for 16 rows