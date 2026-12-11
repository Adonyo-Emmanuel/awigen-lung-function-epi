# =============================================================================
# 00_config.R
# Shared paths, constants and helper functions for the BMJ Open Respiratory
# Research revision analyses (manuscript bmjresp-2026-004934).
#
# Every numbered script sources this file first. Edit the PATHS block only.
# Outputs written to out_dir are aggregate tables (counts, percentages,
# model estimates). Participant-level files are written only to
# out_dir/00_local_data, which is excluded from git by .gitignore.
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(rspiro)
})
options(stringsAsFactors = FALSE, dplyr.summarise.inform = FALSE)

# -----------------------------------------------------------------------------
# PATHS
# Copy the input files below into one folder (input_dir) on the machine where
# you run the scripts. The files are AWI-Gen data and are not part of this
# repository; they are available through the AWI-Gen data access procedure.
# -----------------------------------------------------------------------------
paths <- list(
  # all input copies, never committed: inputs/ inside this folder, or one shared
  # inputs/ folder one level up, used by every dated version of the scripts
  input_dir = if (dir.exists("inputs")) "inputs" else file.path("..", "inputs"),
  out_dir   = "bmj_revision_outputs"    # new outputs only, separate from earlier runs
)

files <- list(
  # Analytical sample of the submitted manuscript (N = 1,619)
  cohort       = file.path(paths$input_dir, "lung_function_data_cleaned.csv"),
  # The same sample before recoding (raw response codes)
  cohort_raw   = file.path(paths$input_dir, "lung_function_data.csv"),
  # HIV status, AWI-Gen wave 2
  hiv          = file.path(paths$input_dir, "spirometry_hiv_phase2.csv"),
  # Spirometry quality-control outputs (repeatability, NHANES III values, manoeuvre-level data)
  nhanes_main  = file.path(paths$input_dir, "awigen_spirometry_repeatable_fev1_repeatable_fvc_NHANES3_AMR.tsv"),
  pre_trials   = file.path(paths$input_dir, "awigen_spirometry_pre_blows_with_REDCap_data.tsv"),
  post_trials  = file.path(paths$input_dir, "awigen_spirometry_post_blows_with_REDCap_data.tsv"),
  # Spirometry REDCap data (pre-test screening)
  redcap_spiro = file.path(paths$input_dir, "spirometry_redcap_data.csv"),
  # Household asset score (ses_c), all AWI-Gen wave 2 participants
  ses          = file.path(paths$input_dir, "ses_data_phase2.csv"),
  # Study site of every AWI-Gen wave 2 participant
  wave2_main   = file.path(paths$input_dir, "awigen2_main_data.csv"),
  # AWI-Gen wave 1 characteristics (script 11 only)
  wave1        = file.path(paths$input_dir, "spirometry_phase1_data.csv"),
  # Optional: the same quality-control output from a later run, in input_dir/gwas_run
  nhanes_main_gwas = file.path(paths$input_dir, "gwas_run",
                               "awigen_spirometry_repeatable_fev1_repeatable_fvc_NHANES3_AMR.tsv")
)

# Guard: outputs must never be written inside the input folder
if (startsWith(normalizePath(paths$out_dir, mustWork = FALSE),
               normalizePath(paths$input_dir, mustWork = FALSE))) {
  stop("out_dir must not be inside input_dir.", call. = FALSE)
}

input_status <- data.frame(file = names(files), present = file.exists(unlist(files)), row.names = NULL)
if (!all(input_status$present[input_status$file != "nhanes_main_gwas"])) {
  print(input_status)
  message("Some input files are missing from ", paths$input_dir, "; scripts that need them will stop.")
}

local_dir <- file.path(paths$out_dir, "00_local_data")   # participant-level, never commit
dir.create(local_dir, recursive = TRUE, showWarnings = FALSE)

# -----------------------------------------------------------------------------
# CONSTANTS
# -----------------------------------------------------------------------------
site_labels <- c("1" = "Agincourt", "2" = "DIMAMO", "3" = "Nairobi",
                 "4" = "Nanoro", "5" = "Navrongo", "6" = "Soweto")
analysis_sites <- c("1", "2", "4", "6")
south_african_sites <- c("1", "2", "6")

# Published analytical sample (Table 1 and Table S2 of the submitted manuscript)
expected <- list(
  n_total       = 1619L,
  n_by_site     = c(Agincourt = 130L, DIMAMO = 49L, Nanoro = 575L, Soweto = 865L),
  n_obstruction = 261L,   # FEV1/FVC < 0.70
  n_low_fvc     = 345L    # FEV1/FVC >= 0.70 and FVC < 80% predicted (NHANES III)
)

base_covariates <- c("age", "height", "sex", "tobacco_use", "gene_site", "ses_quintile")
exposures <- c("solid_fuel_exposure", "tb", "diabetes", "cardio_current",
               "hypertension", "ckd", "hiv_status")
conditions <- c("tb", "diabetes", "cardio_current", "hypertension", "ckd", "hiv_status")

# The selection-process notebook rounds FEV1 and FVC to 3 decimals before applying
# the 250 mL rule (the 2026 GWAS notebook rounds to 5). Scripts 03 and 06 follow it.
qc_round_digits <- 3

# ATS/ERS 2019 repeatability tolerance for age > 6 years (L)
tol_150 <- 0.150
eps <- 1e-9

# -----------------------------------------------------------------------------
# MAIN ANALYSIS (agreed with co-authors, 2 December 2026)
#   Sample   : ATS/ERS 2019 150 mL repeatability criterion (N = 1,060)
#   Equation : GLI-Global (race-neutral)
#   Airflow obstruction : FEV1/FVC < LLN
#   Restrictive spirometric pattern    : FVC < LLN with FEV1/FVC >= LLN
# The 250 mL rule (N = 1,619), the fixed ratio (FEV1/FVC < 0.7), FVC < 80% predicted
# and the other three equations are sensitivity analyses.
# -----------------------------------------------------------------------------
primary_outcomes <- c("airflow_obstruction", "lung_restriction")
add_primary_outcomes <- function(d) {
  d$airflow_obstruction <- d$copd_lln_gliglobal           # FEV1/FVC < LLN (GLI-Global)
  d$lung_restriction    <- d$fvc_lln_preserved_gliglobal  # FVC < LLN with FEV1/FVC >= LLN (GLI-Global)
  d
}

# -----------------------------------------------------------------------------
# HELPERS: input and output
# -----------------------------------------------------------------------------
std_id <- function(x) toupper(gsub("[^[:alnum:]]", "", as.character(x)))

read_any <- function(path, ...) {
  if (!file.exists(path)) stop("File not found: ", path, call. = FALSE)
  dt <- fread(path, na.strings = c("", "NA", "N/A", "NULL"), ...)
  dt <- dt[, !duplicated(names(dt)), with = FALSE]
  as.data.frame(dt)
}

as_flag <- function(x) {
  if (is.logical(x)) return(x)
  y <- toupper(trimws(as.character(x)))
  out <- rep(NA, length(y))
  out[y %in% c("TRUE", "T", "YES", "Y", "1")] <- TRUE
  out[y %in% c("FALSE", "F", "NO", "N", "0")] <- FALSE
  out
}

site_name <- function(code) unname(site_labels[as.character(code)])

# ---- Supplementary table numbers ----------------------------------------------
# Numbered in order of first citation in the manuscript (revision of 2026-12-08).
# Titles and notes carry a tag such as {ST:characteristics}; supp_fill() replaces
# each tag with its number, so renumbering means editing this list only.
supp_tab <- c(
  qc_retention = 1, qc_grades = 2, qc_excluded = 3, responses_250 = 4,
  selection_bias = 5, characteristics = 6, prev_definition_equation = 7, reclassification = 8,
  uni_linear = 9, uni_obstruction = 10, uni_restriction = 11,
  mv_fev1 = 12, mv_fvc = 13, mv_ratio = 14, mv_obstruction = 15, mv_restriction = 16,
  multimorbidity = 17, qc_models_binary = 18, qc_models_continuous = 19,
  effect_pairs = 20, effect_replication = 21, equation_models = 22,
  grid_models_obstruction = 23, grid_models_restriction = 24, grid_prevalence = 25, qc_prevalence = 26
)
stopifnot(!anyDuplicated(supp_tab), all(sort(supp_tab) == seq_along(supp_tab)))
supp_fill <- function(x) {
  for (k in names(supp_tab)) x <- gsub(paste0("{ST:", k, "}"), paste0("S", supp_tab[[k]]), x, fixed = TRUE)
  if (any(grepl("{ST:", x, fixed = TRUE))) stop("Unknown supplementary table tag in: ", x, call. = FALSE)
  x
}
# Word files of consecutive supplementary tables (script 10 writes these; the
# selection-bias table is written by script 11). Names carry the number range.
supp_files <- list(
  AWIGen_quality_control_tables = 1:4,
  AWIGen_supplementary_tables = 6:17,
  AWIGen_sensitivity_tables = 18:26
)

out_path <- function(script_dir, name) {
  d <- file.path(paths$out_dir, script_dir)
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  file.path(d, name)
}

write_out <- function(df, script_dir, name) {
  p <- out_path(script_dir, name)
  fwrite(as.data.frame(df), p)
  cat("  wrote", p, "\n")
  invisible(p)
}

check_equal <- function(observed, expected_value, label, hard = TRUE) {
  ok <- isTRUE(all.equal(as.numeric(observed), as.numeric(expected_value)))
  msg <- sprintf("%s: observed %s, expected %s",
                 label, paste(observed, collapse = "/"), paste(expected_value, collapse = "/"))
  if (ok) {
    cat("  CHECK OK -", msg, "\n")
  } else if (hard) {
    stop("CHECK FAILED - ", msg, call. = FALSE)
  } else {
    warning("CHECK FAILED - ", msg, call. = FALSE)
  }
  invisible(ok)
}

# -----------------------------------------------------------------------------
# PREDICTOR CODING (codebook supplied by the AWI-Gen data team)
#   1 Yes, 0 No, 2 Don't know, 9 Don't know (spirometry questions),
#   -8 Declined to answer, -999 No information, -555 Not applicable (skip logic),
#   blank Missing
# The submitted cleaning recoded -999 and -8 to missing for all variables and 2 to
# missing for the disease variables only. Values such as -555 and 9 were left as
# codes, and height was derived from anth_standing_height before -999 was recoded.
# Corrected coding keeps only valid values; everything else becomes missing.
# -----------------------------------------------------------------------------
code_labels <- c("1" = "Yes", "0" = "No", "2" = "Don't know", "9" = "Don't know",
                 "-8" = "Declined to answer", "-999" = "No information",
                 "-555" = "Not applicable")
binary_predictors <- c("tobacco_use", "tb", "diabetes", "cardio_current", "hypertension", "ckd")
valid_rules <- list(
  sex                 = function(x) x %in% c(0, 1),
  tobacco_use         = function(x) x %in% c(0, 1),
  tb                  = function(x) x %in% c(0, 1),
  diabetes            = function(x) x %in% c(0, 1),
  cardio_current      = function(x) x %in% c(0, 1),
  hypertension        = function(x) x %in% c(0, 1),
  ckd                 = function(x) x %in% c(0, 1),
  solid_fuel_exposure = function(x) x %in% c(0, 1, 2),
  ses_quintile        = function(x) !is.na(x) & x >= 1 & x <= 5 & x == round(x),
  gene_site           = function(x) as.character(x) %in% analysis_sites,
  age                 = function(x) !is.na(x) & x >= 40 & x <= 110,
  height              = function(x) !is.na(x) & x >= 1.20 & x <= 2.20
)
clean_value <- function(x, var) {
  v <- suppressWarnings(as.numeric(as.character(x)))
  if (var == "gene_site") v <- as.character(x)
  ifelse(valid_rules[[var]](v), v, NA)
}

# -----------------------------------------------------------------------------
# SES (corrects the submitted coding)
# The submitted models used SES_tertiles (3 values). The pooled ntile(ses_c, 5)
# in compare_char_regression_models.Rmd ranked all sites together and split tied
# scores by file order. Corrected coding follows the AWI-Gen method (Hazelhurst
# et al. 2024, reference 36): the raw asset score (ses_c, number of household
# assets owned) is grouped into quintiles within each site, with all Wave 2
# participants at that site as the reference population. Cut-points are the
# 20th, 40th, 60th and 80th percentiles of the site distribution, and a score
# equal to a cut-point falls in the lower quintile, so participants with the same
# score always share a quintile and group sizes are close to, not exactly, 20%.
# Dividing the score by the number of assets assessed at a site does not change
# the within-site ranking, so the quintiles are the same for counts or proportions.
# -----------------------------------------------------------------------------
site_quintile <- function(score, site) {
  score <- suppressWarnings(as.numeric(score)); site <- as.character(site)
  out <- rep(NA_integer_, length(score))
  for (s in unique(site[!is.na(site)])) {
    k <- which(site == s & !is.na(score))
    if (!length(k)) next
    cuts <- quantile(score[k], probs = c(0.2, 0.4, 0.6, 0.8), type = 7, names = FALSE)
    out[k] <- findInterval(score[k], cuts, left.open = TRUE) + 1L
  }
  out
}

# -----------------------------------------------------------------------------
# REFERENCE EQUATIONS: predicted values, LLNs, z-scores and outcome definitions
# Adds, for each equation (suffix nhanes3, gli2012, gli2012other, gliglobal), with identical
# column names in every dataset (suffix gli2012other = GLI-2012 "Other/mixed", the SATS 2022
# recommendation for black and mixed-ethnicity South Africans):
#   pred_*, lln_* (fev1, fvc, ratio), z_* (fev1, fvc, ratio), pctpred_fev1/fvc_*,
#   copd_lln_*        FEV1/FVC < LLN
#   restriction_pct80_* FEV1/FVC >= 0.70 and FVC < 80% predicted
#   fvc_lln_*         FVC < LLN (regardless of FEV1/FVC)
#   fvc_lln_preserved_* FVC < LLN and FEV1/FVC >= LLN
#   gold_*            GOLD stage (FEV1 % predicted) among FEV1/FVC < 0.70
# plus copd_fixed (FEV1/FVC < 0.70, no equation) and NHANES III PEF (L/min).
# NHANES III and GLI-2012 use the African American equations (ethnicity 2);
# GLI-Global is race-neutral.
# -----------------------------------------------------------------------------
add_reference_equations <- function(d) {
  a <- as.numeric(d$age); h <- as.numeric(d$height); g <- rspiro_gender(d$sex)
  eqs <- list(
    nhanes3   = list(pred = function(p) pred_NHANES3(a, h, g, 2, param = p),
                     lln  = function(p) LLN_NHANES3(a, h, g, 2, param = p),
                     z    = function(...) zscore_NHANES3(a, h, g, 2, ...)),
    gli2012   = list(pred = function(p) suppressWarnings(pred_GLI(a, h, g, 2, param = p)),
                     lln  = function(p) suppressWarnings(LLN_GLI(a, h, g, 2, param = p)),
                     z    = function(...) suppressWarnings(zscore_GLI(a, h, g, 2, ...))),
    gli2012other = list(pred = function(p) suppressWarnings(pred_GLI(a, h, g, 5, param = p)),
                        lln  = function(p) suppressWarnings(LLN_GLI(a, h, g, 5, param = p)),
                        z    = function(...) suppressWarnings(zscore_GLI(a, h, g, 5, ...))),
    gliglobal = list(pred = function(p) suppressWarnings(pred_GLIgl(a, h, g, param = p)),
                     lln  = function(p) suppressWarnings(LLN_GLIgl(a, h, g, param = p)),
                     z    = function(...) suppressWarnings(zscore_GLIgl(a, h, g, ...))))
  fev1 <- as.numeric(d$fev1); fvc <- as.numeric(d$fvc); ratio <- as.numeric(d$fev1_fvc)
  d$copd_fixed <- as.integer(ratio < 0.70)
  for (e in names(eqs)) {
    f <- eqs[[e]]
    d[[paste0("pred_fev1_", e)]]  <- f$pred("FEV1")
    d[[paste0("pred_fvc_", e)]]   <- f$pred("FVC")
    d[[paste0("pred_ratio_", e)]] <- f$pred("FEV1FVC")
    d[[paste0("lln_fev1_", e)]]   <- f$lln("FEV1")
    d[[paste0("lln_fvc_", e)]]    <- f$lln("FVC")
    d[[paste0("lln_ratio_", e)]]  <- f$lln("FEV1FVC")
    d[[paste0("z_fev1_", e)]]     <- f$z(FEV1 = fev1)
    d[[paste0("z_fvc_", e)]]      <- f$z(FVC = fvc)
    d[[paste0("z_ratio_", e)]]    <- f$z(FEV1FVC = ratio)
    pf1 <- 100 * fev1 / d[[paste0("pred_fev1_", e)]]
    pfv <- 100 * fvc / d[[paste0("pred_fvc_", e)]]
    d[[paste0("pctpred_fev1_", e)]] <- pf1
    d[[paste0("pctpred_fvc_", e)]]  <- pfv
    lr <- d[[paste0("lln_ratio_", e)]]; lf <- d[[paste0("lln_fvc_", e)]]
    d[[paste0("copd_lln_", e)]]            <- as.integer(ratio < lr)
    d[[paste0("restriction_pct80_", e)]]   <- as.integer(ratio >= 0.70 & pfv < 80)
    d[[paste0("fvc_lln_", e)]]             <- as.integer(fvc < lf)
    d[[paste0("fvc_lln_preserved_", e)]]   <- as.integer(fvc < lf & ratio >= lr)
    d[[paste0("gold_", e)]] <- ifelse(is.na(pf1) | is.na(ratio), NA_character_,
                               ifelse(ratio >= 0.70, "No obstruction",
                               ifelse(pf1 >= 80, "GOLD 1", ifelse(pf1 >= 50, "GOLD 2",
                               ifelse(pf1 >= 30, "GOLD 3", "GOLD 4")))))
  }
  d$pred_pef_nhanes3 <- 60 * pred_NHANES3(a, h, g, 2, param = "PEF")   # L/s to L/min
  d$lln_pef_nhanes3  <- 60 * LLN_NHANES3(a, h, g, 2, param = "PEF")
  d$pctpred_pef_nhanes3 <- 100 * as.numeric(d$pef) / d$pred_pef_nhanes3
  d
}

# -----------------------------------------------------------------------------
# HIV STATUS (corrects the submitted coding, AE-03)
# Wave 2 design: participants who reported a known positive status were not
# offered voluntary testing; testing was offered to those who did not know
# their status. The submitted coding also assigned 0 to untested participants.
# Corrected coding:
#   1  = self-reported known positive status (hiv_positive == 1), or positive
#        on voluntary testing (result_hiv == 1)
#   0  = negative on voluntary testing (result_hiv == 0)
#   NA = not tested
# Self-reported known positive status takes precedence over any test result,
# following the testing protocol.
# -----------------------------------------------------------------------------
derive_hiv_status <- function(hiv_positive, result_hiv) {
  sr <- suppressWarnings(as.numeric(hiv_positive))
  tr <- suppressWarnings(as.numeric(result_hiv))
  case_when(sr %in% 1 ~ 1L,
            tr %in% 1 ~ 1L,
            tr %in% 0 ~ 0L,
            TRUE ~ NA_integer_)
}

hiv_source <- function(hiv_positive, result_hiv) {
  sr <- suppressWarnings(as.numeric(hiv_positive))
  tr <- suppressWarnings(as.numeric(result_hiv))
  case_when(sr %in% 1 ~ "Positive, self-reported known status",
            tr %in% 1 ~ "Positive, voluntary test",
            tr %in% 0 ~ "Negative, voluntary test",
            TRUE ~ "Not tested")
}

# -----------------------------------------------------------------------------
# HELPERS: descriptive statistics
# -----------------------------------------------------------------------------
wilson_ci <- function(x, n, conf = 0.95) {
  z <- qnorm(1 - (1 - conf) / 2)
  p <- ifelse(n > 0, x / n, NA_real_)
  centre <- (p + z^2 / (2 * n)) / (1 + z^2 / n)
  half <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / (1 + z^2 / n)
  data.frame(pct = 100 * p, ci_low = 100 * (centre - half), ci_high = 100 * (centre + half))
}

# Prevalence of one or more 0/1 indicators, overall and by site
prevalence_table <- function(data, indicators, by = "site") {
  rows <- list()
  groups <- c("Overall", sort(unique(as.character(data[[by]]))))
  for (ind in indicators) {
    for (g in groups) {
      d <- if (g == "Overall") data else data[as.character(data[[by]]) == g, , drop = FALSE]
      v <- d[[ind]]
      n <- sum(!is.na(v)); x <- sum(v == 1, na.rm = TRUE)
      rows[[length(rows) + 1]] <- cbind(
        data.frame(indicator = ind, group = g, n = n, cases = x),
        round(wilson_ci(x, n), 1)
      )
    }
  }
  bind_rows(rows)
}

# Counts and percentages of a categorical variable by site, missing shown explicitly
category_by_site <- function(data, var, by = "site") {
  d <- data.frame(group = as.character(data[[by]]),
                  value = ifelse(is.na(data[[var]]), "Missing", as.character(data[[var]])))
  overall <- d; overall$group <- "Overall"
  bind_rows(overall, d) %>%
    count(group, value, name = "n") %>%
    group_by(group) %>%
    mutate(pct = round(100 * n / sum(n), 1)) %>%
    ungroup() %>%
    mutate(variable = var) %>%
    select(variable, group, value, n, pct)
}

cohen_kappa <- function(a, b) {
  ok <- !is.na(a) & !is.na(b)
  a <- factor(a[ok], levels = c(0, 1)); b <- factor(b[ok], levels = c(0, 1))
  tab <- table(a, b); n <- sum(tab)
  po <- sum(diag(tab)) / n
  pe <- sum(rowSums(tab) * colSums(tab)) / n^2
  data.frame(n = n,
             both_0 = tab["0", "0"], a1_b0 = tab["1", "0"], a0_b1 = tab["0", "1"], both_1 = tab["1", "1"],
             agreement_pct = round(100 * po, 1), kappa = round((po - pe) / (1 - pe), 3))
}

# -----------------------------------------------------------------------------
# HELPERS: regression (mirrors awigen_lung_function_regression_models_with_predictors.R
# and awigen_copd_determinants_logistic_regression.R)
# -----------------------------------------------------------------------------
# HIV status was ascertained at the South African sites only (testing was not offered
# in Burkina Faso), so HIV is set to missing elsewhere and every HIV model is restricted
# to Agincourt, DIMAMO and Soweto. restrict_hiv = FALSE is used only for the comparison
# of ascertainment populations in script 03.
prepare_model_data <- function(df, site_ref = "6", restrict_hiv = TRUE) {
  if (restrict_hiv && "hiv_status" %in% names(df)) {
    df$hiv_status[!as.character(df$gene_site) %in% south_african_sites] <- NA
  }
  df %>%
    mutate(
      age = as.numeric(age),
      height = as.numeric(height),           # metres (descriptive tables)
      height_dm = as.numeric(height) * 10,   # per 10 cm, used in every model
      ses_quintile = as.numeric(ses_quintile),
      sex = relevel(factor(sex), ref = "0"),
      tobacco_use = relevel(factor(tobacco_use), ref = "0"),
      gene_site = relevel(factor(as.character(gene_site)), ref = site_ref),
      across(any_of(exposures), ~ relevel(factor(.x), ref = "0"))
    )
}

tidy_fit <- function(fit, type) {
  co <- summary(fit)$coefficients
  # Wald confidence intervals, consistent with the Wald P values reported alongside them
  ci <- if (type == "linear") confint(fit) else confint.default(fit)
  out <- data.frame(term = rownames(co), estimate = co[, 1], p_value = co[, 4],
                    ci_low = ci[rownames(co), 1], ci_high = ci[rownames(co), 2],
                    row.names = NULL)
  if (type == "logistic") {
    out$estimate <- exp(out$estimate); out$ci_low <- exp(out$ci_low); out$ci_high <- exp(out$ci_high)
  }
  out$n_model <- nobs(fit)
  out
}

# ORs as "OR 1.70 (95% CI: 1.50-1.80)"; betas keep a comma because bounds can be negative
format_estimate <- function(est, lo, hi, type) {
  type <- rep_len(type, length(est))   # a single type must apply to every row
  ifelse(type == "logistic",
         sprintf("OR %.2f (95%% CI: %.2f-%.2f)", est, lo, hi),
         sprintf("β %.3f (95%% CI: %.3f, %.3f)", est, lo, hi))
}

# Base model plus each exposure added separately; returns exposure and site terms
fit_exposure_models <- function(data, outcome, type = c("linear", "logistic"),
                                base = base_covariates, extra = exposures,
                                keep_site_terms = TRUE) {
  type <- match.arg(type)
  base_use <- base
  base_use[base_use == "height"] <- "height_dm"   # height per 10 cm in every model
  if (n_distinct(data$gene_site) < 2) base_use <- setdiff(base_use, "gene_site")
  fam <- if (type == "logistic") binomial() else gaussian()
  fit_one <- function(terms) {
    f <- as.formula(paste(outcome, "~", paste(terms, collapse = " + ")))
    if (type == "logistic") glm(f, data = data, family = fam) else lm(f, data = data)
  }
  res <- list()
  base_fit <- fit_one(base_use)
  tb <- tidy_fit(base_fit, type); tb$model <- "Base model"
  res[[1]] <- tb
  for (x in extra) {
    if (!x %in% names(data) || n_distinct(na.omit(data[[x]])) < 2) next
    t <- tidy_fit(fit_one(c(base_use, x)), type)
    t$model <- paste("Base model +", x)
    res[[length(res) + 1]] <- t
  }
  out <- bind_rows(res) %>% mutate(outcome = outcome, type = type)
  keep <- out$model != "Base model" & mapply(function(term, model) {
    startsWith(term, sub("Base model \\+ ", "", model))
  }, out$term, out$model)
  # Base-model covariates (age, height, sex, smoking status, SES) and study site are
  # reported from the base model, as in the main tables (S6-S10)
  if (keep_site_terms) keep <- keep | (out$model == "Base model" & out$term != "(Intercept)")
  out[keep, ] %>%
    mutate(term = ifelse(startsWith(term, "gene_site"),
                         paste0("Site ", site_name(sub("gene_site", "", term)), " (vs Soweto)"), term),
           estimate_ci = format_estimate(estimate, ci_low, ci_high, type),
           p_value = signif(p_value, 3)) %>%   # estimates kept at full precision
    select(outcome, type, model, term, n_model, estimate, ci_low, ci_high, estimate_ci, p_value)
}

# Main models across the five outcomes used in the manuscript
fit_all_outcomes <- function(data, binary_outcomes = primary_outcomes,
                             site_ref = "6", extra = exposures) {
  md <- prepare_model_data(data, site_ref = site_ref)
  bind_rows(
    fit_exposure_models(md, "fev1", "linear", extra = extra),
    fit_exposure_models(md, "fvc", "linear", extra = extra),
    fit_exposure_models(md, "fev1_fvc", "linear", extra = extra),
    lapply(binary_outcomes, function(o) fit_exposure_models(md, o, "logistic", extra = extra))
  )
}

# -----------------------------------------------------------------------------
# HELPERS: reference equations (rspiro; height in metres; gender 1 = male, 2 = female)
# -----------------------------------------------------------------------------
rspiro_gender <- function(sex) ifelse(as.character(sex) == "1", 1L, 2L)

# -----------------------------------------------------------------------------
# HELPERS: manoeuvre-level quality control (used by scripts 01 and 04)
# Same selection steps as awigen_repeatability_assessement_participants_selection_process.Rmd,
# which produced the published sample: first test day, first eight blows ordered by test
# date-time, >= 2 blows, >= 1 acceptable. (The 2026 GWAS notebook also drops blows with
# FEV1 >= FVC; the selection-process notebook does not.)
# ATS/ERS 2019 150 mL criterion: >= 2 acceptable blows with the two largest acceptable
# FEV1 and FVC each within 150 mL.
# -----------------------------------------------------------------------------
top2_diff <- function(v) {
  v <- sort(v[!is.na(v)], decreasing = TRUE)
  if (length(v) < 2) NA_real_ else v[1] - v[2]
}

# Replicates the published rule: best acceptable value with any other blow within 250 mL
main_rule <- function(x, acc) {
  if (!any(acc %in% TRUE)) return(FALSE)
  x <- round(x, qc_round_digits)
  best <- max(x[acc %in% TRUE], na.rm = TRUE)
  best_row <- which(acc %in% TRUE & x == best)[1]
  any(abs(x[-best_row] - best) <= 0.250 + eps, na.rm = TRUE)
}

spirometry_qc_metrics <- function() {
  pre <- read_any(files$pre_trials, sep = "\t") %>%
    mutate(study_id = std_id(patient_id),
           accepted = as_flag(trial_accepted),
           accepted_system = if ("trial_accepted_by_system" %in% names(.)) as_flag(trial_accepted_by_system) else NA,
           grade_system = if ("quality_grade_by_system" %in% names(.)) as.character(quality_grade_by_system) else NA_character_,
           test_day = as.Date(substr(as.character(test_date), 1, 10)),
           .row = row_number())
  pre_sel <- pre %>%
    mutate(test_dt = as.POSIXct(as.character(test_date), format = "%Y-%m-%d %H:%M:%S")) %>%
    group_by(study_id) %>%
    filter(test_day == min(test_day, na.rm = TRUE)) %>%
    arrange(test_dt, .row, .by_group = TRUE) %>%
    filter(row_number() <= 8) %>%
    ungroup()
  qc <- pre_sel %>%
    group_by(study_id) %>%
    summarise(
      n_blows = n(),
      n_acceptable = sum(accepted %in% TRUE),
      n_acceptable_system = sum(accepted_system %in% TRUE),
      n_override_blows = sum(!is.na(accepted_system) & accepted != accepted_system),
      fev1_best_acc = suppressWarnings(max(fev1[accepted %in% TRUE])),
      fvc_best_acc = suppressWarnings(max(fvc[accepted %in% TRUE])),
      fev1_top2_diff = top2_diff(fev1[accepted %in% TRUE]),
      fvc_top2_diff = top2_diff(fvc[accepted %in% TRUE]),
      main_rule_fev1 = main_rule(fev1, accepted),
      main_rule_fvc = main_rule(fvc, accepted),
      grade_ndd = first(na.omit(as.character(quality_grade))),
      grade_ndd_system = first(na.omit(grade_system))
    ) %>%
    mutate(across(c(fev1_best_acc, fvc_best_acc), ~ ifelse(is.finite(.x), .x, NA_real_)),
           max_top2_diff = pmax(fev1_top2_diff, fvc_top2_diff),
           ats2019_150 = n_acceptable >= 2 & fev1_top2_diff <= tol_150 + eps & fvc_top2_diff <= tol_150 + eps,
           ats2019_150 = ifelse(is.na(ats2019_150), FALSE, ats2019_150))
  list(pre_sel = pre_sel, qc = qc)
}

cat("Config loaded. Outputs go to:", normalizePath(paths$out_dir, mustWork = FALSE), "\n")
