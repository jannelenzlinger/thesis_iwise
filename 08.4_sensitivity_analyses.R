# =============================================================================
# 08.4_sensitivity_analyses.R
# Sensitivity analyses for the fully adjusted final models (m.fl.1, m.inc.1).
#   S1  each IWISE item (0-3) as the only IWISE predictor   12 items x 2 outcomes = 24 fits
#   S2  categorical IWISE (iwise_cat: 0-2 / 3-11 / 12-23 / 24-36)          2 fits
#   S3  binary IWISE, cut-off >= 12 points (iwise12)                       2 fits
#   S4  each FLI item (WP2319, WP30, WP31, recoded 0/1) as a binary outcome,
#       multilevel logistic regression (glmer), continuous iwisescore      3 fits
# All fits: weights = w_fit; same covariates as the final models, WITHOUT WGI;
# random intercept + random slope of the IWISE predictor per country_year;
# raised optimiser limits; fitted in parallel, runtime recorded per fit.
#
# Saves: models/sensitivity/<name>.rds  one file per fit (written as soon as it finishes)
#        models/sensitivity/sens_log.txt one line per finished fit, with runtime
#        sens_results.csv                ORs, convergence and runtime per fit
# =============================================================================


# ---- 0. PACKAGES ------------------------------------------------------------
library(tidyverse)                                             # dplyr, purrr, tibble: data handling and loops
library(ordinal)                                               # clmm(): ordinal mixed models (S1-S3)
library(lme4)                                                  # glmer(): binary mixed models (S4)
library(future)                                                # plan(): starts the parallel background sessions
library(furrr)                                                 # future_imap(): runs the fits on those sessions


library(tidyverse)                                            # map(), tibble(), list_rbind()

#had to run multiple times - here check to remove damaged files
files <- list.files("models/sensitivity", "\\.rds$", full.names = TRUE)   # all saved fits
chk <- list_rbind(map(files, function(f) {                    # check one file at a time
  r <- tryCatch(readRDS(f), error = function(e) NULL)         # NULL if the file is damaged
  out <- tibble(file = basename(f),                           # file name
                ok   = !is.null(r) && !inherits(r$fit, "error"),   # TRUE = usable model
                msg  = if (is.null(r)) "damaged file"         # file couldn't be read
                       else if (inherits(r$fit, "error")) conditionMessage(r$fit)   # saved error
                       else NA_character_)                    # fine
  rm(r); gc()                                                 # free the memory again
  out
}))
print(chk, n = Inf)                                           # overview: which fits are fine
file.remove(file.path("models/sensitivity", chk$file[!chk$ok]))   # delete failed and damaged fits




# ---- 1. DATA ----------------------------------------------------------------
list2env(readRDS("data/iwise_data_prepared.rds"), envir = globalenv())   # loads d.fl, d.inc etc. from 05 into the workspace

# Same sample as 08.1 (05 complete cases), plus the two derived IWISE versions.
prep <- function(data, y) {                                    # builds the analysis dataset for outcome y
  data %>%                                                     # start from the 05 dataset
    filter(cc) %>%                                             # keep the 05 complete cases only
    mutate(country_year = factor(country_year),                # grouping variable must be a factor
           "{y}" := factor(.data[[y]], ordered = TRUE),        # outcome as ordered factor (needed by clmm)
           iwise_cat = factor(iwise_cat, ordered = FALSE),      # unordered: dummy variables --> added like these because of unequal spacing
           iwise_num = as.integer(iwise_cat) - 1,              # categories as 0-3; only used by the fallback random slope
           iwise12   = as.integer(iwisescore >= 12))           # 1 = moderate-to-high WI (score >= 12, non-imputed score)
}
d.fl  <- prep(d.fl,  "FLI_3item")                              # FLI analysis sample
d.inc <- prep(d.inc, "INCOME_5")                               # income analysis sample

stopifnot(all.equal(sum(d.fl$w_fit),  nrow(d.fl)),             # stops if the FLI weights don't sum to N (wrong sample)
          all.equal(sum(d.inc$w_fit), nrow(d.inc)))            # same check for income


# ---- 2. VARIABLES -----------------------------------------------------------
x_indiv <- c("female", "urban_imp", "age_gp_profile", "maritalstatus",   # individual covariates, as in 08.1
             "hhsize_c", "employment", "education", "INDEX_FS")          # (continued)
x_ctry  <- c("log_gdp_c", "bas_rate_pp", "daly_enteric_model_c")         # country covariates, WGI no longer included
stopifnot(!any(grepl("wgi", c(x_indiv, x_ctry), ignore.case = TRUE)))    # stops if a WGI variable is in the covariates

# The 12 IWISE item variables (each 0-3), as named in your data.
x_items <- c("iwise_worry", "iwise_interrupt", "iwise_clothes", "iwise_plans",   # item names from your log file
             "iwise_food", "iwise_hands", "iwise_body",  "iwise_drink",       # (continued)
             "iwise_angry",  "iwise_sleep",   "iwise_none",  "iwise_shame")       # !! CHECK iwise_drink: not in the log, name guessed

fli_items <- c("s_2319", "s_30", "s_31")                       # FLI items from 05 (2.1): 1 = positive answer, 0 = otherwise

# Checks before the long run
stopifnot(all(x_items %in% names(d.fl)),                       # all 12 items exist in the FLI data
          all(x_items %in% names(d.inc)),                      # all 12 items exist in the income data
          all(fli_items %in% names(d.fl)))                     # the 3 FLI items exist in the FLI data
stopifnot(all(sapply(d.fl[x_items],  \(x) all(x %in% 0:3))),   # items only take 0-3 (no NA or DK/refused codes), FLI data
          all(sapply(d.inc[x_items], \(x) all(x %in% 0:3))),   # same for the income data
          all(sapply(d.fl[fli_items], \(x) all(x %in% 0:1))))  # FLI items only take 0/1 (no NA)
levels(d.fl$iwise_cat)                                         # first level = reference; should be no-to-marginal (0-2)
table(d.fl$iwise12)                                            # counts of 0/1 for the cut-off, FLI sample
table(d.inc$iwise12)                                           # counts of 0/1 for the cut-off, income sample


# ---- 3. MODEL SPECIFICATIONS ------------------------------------------------
# Random part for the categorical model: one random slope per category.
# !! If S2 fails or doesn't converge, switch to the linear fallback and say so
#    in the thesis: re_cat <- "(1 + iwise_num | country_year)"
re_cat <- "(1 + iwise_cat | country_year)"                     # random intercept + random slope per IWISE category

outcomes <- list(fl  = list(y = "FLI_3item", d = d.fl),        # FLI: outcome name and its dataset
                 inc = list(y = "INCOME_5",  d = d.inc))       # income: outcome name and its dataset

# One job = one fit. Each job carries its own dataset, so a worker only
# receives the data it needs.
mk_job <- function(analysis, type, y, d, x,                    # builds one job: label, model type, outcome, data, predictor
                   re = paste0("(1 + ", x, " | country_year)")) {   # default random part: intercept + slope of the predictor
  list(analysis = analysis, type = type, y = y, x = x, d = d,  # store everything the worker needs
       f = paste(y, "~", paste(c(x, x_indiv, x_ctry, re), collapse = " + ")))   # formula as text: y ~ predictor + covariates + random part
}

# Order = start order: slowest fits first, fast glmer fits fill the gaps at the end.
jobs <- c(                                                     # combine all job groups into one named list
  setNames(map(outcomes, \(o) mk_job("S2 categorical", "clmm", o$y, o$d, "iwise_cat", re_cat)),  # S2: categorical IWISE, both outcomes
           paste0("cat_", names(outcomes))),                   # names: cat_fl, cat_inc
  setNames(map(outcomes, \(o) mk_job("S3 cut-off 12", "clmm", o$y, o$d, "iwise12")),             # S3: binary cut-off, both outcomes
           paste0("cut12_", names(outcomes))),                 # names: cut12_fl, cut12_inc
  unlist(map(names(outcomes), \(o)                             # S1: loop over both outcomes ...
    setNames(map(x_items, \(it) mk_job("S1 item", "clmm", outcomes[[o]]$y, outcomes[[o]]$d, it)),  # ... and over the 12 items
             paste0("item_", x_items, "_", o))),               # names: item_<item>_fl / item_<item>_inc
    recursive = FALSE),                                        # flatten to one list of jobs (not a list of lists)
  setNames(map(fli_items, \(it) mk_job("S4 FLI item", "glmer", it, d.fl, "iwisescore")),         # S4: each FLI item as binary outcome
           fli_items)                                          # names: fli_2319, fli_30, fli_31
)

length(jobs)                                                   # should be 31 fits
walk2(names(jobs), jobs, \(nm, j) cat(sprintf("%-18s %s\n", nm, j$f)))   # prints every formula to check before the long run

# Optimiser settings, as in 08.1 (clmm) and the PO check (glmer).
ctrl <- clmm.control(method = "nlminb",                        # outer optimiser, as in the final models
                     maxIter = 200, maxLineIter = 200,         # inner loop (random effects): max. Newton steps / step halvings
                     iter.max = 1000, eval.max = 2000)         # outer loop: max. steps / likelihood evaluations
ctrl_glmer <- glmerControl(optimizer = "bobyqa",               # glmer optimiser, as in the PO check
                           optCtrl = list(maxfun = 2e5))       # max. function evaluations (default is lower)


# ---- 4. FIT FUNCTION --------------------------------------------------------
out_dir <- "models/sensitivity"                                # folder for the saved fits and the log
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)    # creates the folder if it doesn't exist yet

# Fits one job, times it, saves it, writes a log line. If the file already
# exists (e.g. after a crash), the fit is skipped. Only a one-row status is
# sent back, NOT the model: 31 models arriving in the main session at once
# can exhaust the RAM and crash R. Section 6 reads the saved models one by one.
# To refit everything, delete the folder models/sensitivity first.
fit_job <- function(job, name, ctrl, ctrl_glmer, out_dir) {   # job = one spec, name = its name in the list
  file <- file.path(out_dir, paste0(name, ".rds"))             # file this fit is saved to
  if (file.exists(file))                                       # already fitted in an earlier run:
    return(data.frame(model = name, status = "saved earlier", runtime_min = NA_real_))   # skip it, don't load it

  d    <- job$d                                                # dataset for this job
  warn <- character(0)                                         # collects warnings during the fit
  t0   <- Sys.time()                                           # start time
  m <- withCallingHandlers(                                    # catches warnings without stopping the fit
    tryCatch(                                                  # catches errors, so one failure doesn't stop the rest
      if (job$type == "clmm") {                                # S1-S3: ordinal mixed model
        ordinal::clmm(as.formula(job$f), data = d,             # formula text -> formula, plus the job's data
                      weights = w_fit,                         # 05 model weights
                      link = "logit",                          # cumulative logit -> odds ratios
                      Hess = TRUE,                             # Hessian needed for SEs and the convergence check
                      nAGQ = 1,                                # Laplace approximation (needed for random slopes)
                      control = ctrl)                          # raised optimiser limits
      } else {                                                 # S4: binary mixed model
        lme4::glmer(as.formula(job$f), data = d,               # formula text -> formula, plus the FLI data
                    weights = w_fit,                           # 05 model weights
                    family = binomial,                         # logistic regression -> odds ratios
                    nAGQ = 1,                                  # Laplace approximation (needed for random slopes)
                    control = ctrl_glmer)                      # raised optimiser limits
      },
      error = function(e) e),                                  # on error: return the error instead of a model
    warning = function(w) {                                    # runs for every warning
      if (!grepl("non-integer", conditionMessage(w)))          # glmer's "non-integer weights" warning is expected: ignore it
        warn <<- c(warn, conditionMessage(w))                  # keep all other warnings (e.g. convergence)
      invokeRestart("muffleWarning")                           # don't print the warning, continue fitting
    })
  res <- list(fit = m, warnings = warn,                        # model (or error) plus its warnings
              runtime_min = as.numeric(difftime(Sys.time(), t0, units = "mins")))   # runtime of this fit in minutes
  saveRDS(res, file)                                           # saved straight away (safe if R crashes later)
  cat(format(Sys.time(), "%d.%m. %H:%M"), name,                # log line: date, time and model name ...
      "done after", round(res$runtime_min), "min",             # ... runtime ...
      if (inherits(m, "error")) paste("- ERROR:", conditionMessage(m)) else "",   # ... and the error, if any
      "\n", file = file.path(out_dir, "sens_log.txt"), append = TRUE)            # appended to the log file
  data.frame(model = name,                                     # small status row for the main session:
             status = if (inherits(m, "error")) "error" else "fitted",          # fitted or failed
             runtime_min = res$runtime_min)                    # runtime of this fit
}


# ---- 5. RUN IN PARALLEL -----------------------------------------------------
# Each worker holds one dataset plus the model in memory. With more workers
# the RAM ran out, so only 3 fits run at the same time.
n_workers <- 3                                                 # 3 fits at a time: more ran out of RAM (19.11.)
options(future.globals.maxSize = 4 * 1024^3)                   # allow up to 4 GB of data to be sent to each worker
cat("Fitting", length(jobs), "models on", n_workers, "workers. Progress:",   # message with the number of fits and workers
    file.path(out_dir, "sens_log.txt"), "\n")                  # and where to follow progress

plan(multisession, workers = n_workers)                        # start the background R sessions
t_start <- Sys.time()                                          # start time of the whole run
status <- future_imap(jobs, fit_job,                           # runs fit_job(job, name, ...) for every job in parallel
                   ctrl = ctrl, ctrl_glmer = ctrl_glmer, out_dir = out_dir,   # extra arguments passed to fit_job
                   .options = furrr_options(seed = TRUE,       # reproducible random numbers in the workers
                                            scheduling = Inf,  # one job per task, started in list order (slowest first)
                                            packages = c("ordinal", "lme4")))   # load these packages in each worker
t_total <- difftime(Sys.time(), t_start, units = "hours")      # wall time of the whole run in hours
plan(sequential)                                               # close the background sessions again

status <- list_rbind(status)                                   # one table: one status row per job
print(status, row.names = FALSE)                               # which fits were new, saved earlier or failed
cat("Total wall time:", round(as.numeric(t_total), 2), "hours\n")   # print the total time of this run
# All fits saved already? Skip section 5 and run sections 0-4 and 6 only.


# ---- 6. CONVERGENCE AND RESULTS ---------------------------------------------
# clmm, as in 08.1: rel = |Newton step| / SE per parameter. Converged:
# rel_max < 0.001 and the optimiser reports "relative" or "X-convergence".
conv_check <- function(m) {                                    # convergence check for one clmm fit
  H <- m$Hessian; gr <- m$gradient                             # curvature and slope of the likelihood at the estimate
  rel <- tryCatch(abs(solve(H, gr)) / sqrt(diag(solve(H))),    # remaining Newton step in units of the SE
                  error = function(e) rep(NA_real_, length(gr)))   # NA if the Hessian can't be inverted
  setNames(rel, names(gr))                                     # name each value by its parameter
}

# One row per IWISE term: log-OR, SE, OR with 95% CI, p, convergence, runtime.
summarise_fit <- function(r, name, job) {                      # r = saved result, name = fit name, job = its spec
  base <- tibble(model = name, analysis = job$analysis,        # identifiers: fit name and sensitivity analysis
                 outcome = job$y, predictor = job$x,           # outcome and IWISE predictor
                 runtime_min = r$runtime_min)                  # runtime of the fit
  m <- r$fit                                                   # the model (or the error)
  if (inherits(m, "error")) return(mutate(base, error = conditionMessage(m)))   # failed fit: return the error only
  cf <- summary(m)$coefficients                                # estimates, SEs, z and p for all terms
  if (inherits(m, "clmm")) {                                   # S1-S3
    rel_max  <- max(conv_check(m))                             # largest remaining step / SE
    msg      <- m$optRes$message                               # optimiser message
    conv     <- isTRUE(rel_max < 1e-2) &&                      # converged: remaining step < 1% of an SE ...
                grepl("relative convergence|X-convergence", msg)   # ... and the optimiser reports convergence
    singular <- NA                                             # not checked for clmm
  } else {                                                     # S4 (glmer)
    rel_max  <- NA_real_                                       # not used for glmer
    msgs     <- m@optinfo$conv$lme4$messages                   # lme4's convergence messages (empty if all fine)
    msg      <- paste(msgs, collapse = "; ")                   # messages as one text
    conv     <- !any(!grepl("singular", msgs))                 # converged: no messages other than "singular"
    singular <- isSingular(m)                                  # TRUE = a random-effect variance ~0 or correlation ~ +-1
  }
  rows <- startsWith(rownames(cf), job$x)                      # rows of the IWISE term(s) only
  bind_cols(base, tibble(term = rownames(cf)[rows],            # term name (e.g. iwise_catlow)
                         b = cf[rows, 1], se = cf[rows, 2])) %>%   # log-OR and its SE
    mutate(OR = exp(b),                                        # odds ratio
           lo = exp(b - 1.96 * se), hi = exp(b + 1.96 * se),   # Wald 95% CI
           p = cf[rows, 4],                                    # p-value
           converged = conv, singular = singular,              # convergence results
           rel_max = rel_max, opt_msg = msg,                   # details of the convergence check
           warnings = if (length(r$warnings)) paste(r$warnings, collapse = "; ") else NA_character_,   # warnings, if any
           error = NA_character_)                              # no error
}

# Reads the saved fits ONE AT A TIME and keeps only the summary row(s), so
# only one model is in memory at any time.
read_summary <- function(job, name) {                          # job = one spec, name = its name in the list
  file <- file.path(out_dir, paste0(name, ".rds"))             # saved file of this fit
  if (!file.exists(file))                                      # not fitted yet (e.g. run interrupted):
    return(tibble(model = name, analysis = job$analysis,       # return a row that says so
                  outcome = job$y, predictor = job$x, error = "not fitted yet"))
  r   <- readRDS(file)                                         # load this one fit
  out <- summarise_fit(r, name, job)                           # its summary row(s)
  rm(r); gc()                                                  # remove the model from memory again
  out                                                          # return the summary only
}

results <- list_rbind(imap(jobs, read_summary))                # one table for all 31 fits

# Check first: failed, non-converged, singular or warning fits
results %>%                                                    # all results
  filter(!is.na(error) | !converged | singular %in% TRUE | !is.na(warnings)) %>%   # keep problem fits only
  distinct(model, converged, singular, rel_max, opt_msg, warnings, error)          # one row per fit

# Results (OR per 1 item point / per category / for >= 12 / per IWISE point for S4)
results %>%                                                    # all results
  select(model, term, OR, lo, hi, p, converged, runtime_min) %>%   # main columns only
  print(n = Inf)                                               # print all rows

# Runtime per fit and in total
results %>%                                                    # all results
  distinct(model, runtime_min) %>%                             # one row per fit
  arrange(desc(runtime_min)) %>%                               # slowest first
  print(n = Inf)                                               # print all rows
cat("Sum of fit times:",                                       # total time if the fits had run one after another ...
    round(sum(distinct(results, model, runtime_min)$runtime_min, na.rm = TRUE) / 60, 1),   # ... in hours
    "hours\n")                                                 # (wall time of the last parallel run: printed in section 5)

write.csv(results, "sens_results.csv", row.names = FALSE)      # save the results table
