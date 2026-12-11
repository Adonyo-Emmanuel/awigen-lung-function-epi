# =============================================================================
# 06_reference_equation_comparison.R
# Compares the reference equations requested by the editor (comments 5 and 5b):
#   GLI-Global (race-neutral, Bowerman 2023), the main equation
#   NHANES III African American (equation of the original submission, Hankinson 1999)
#   GLI-2012 African American (race-specific, Quanjer 2012)
# Prevalence, reclassification and models by equation use the main analytical sample
# (ATS/ERS 150 mL criterion); the sensitivity grid repeats them under both QC rules.
# and derives LLN-based outcomes alongside the published fixed-ratio and
# percent-predicted definitions.
#
# Reviewer comments: R2-01 (FEV1/FVC < LLN), R2-02 (FVC < LLN, with and without
#   obstruction), AE-05 and AE-05b (GLI-Global versus race-specific equations,
#   reclassification, whether associations and site differences persist)
# Age ranges: NHANES III adult equations were derived up to 80 years; rspiro
#   extrapolates them from 80 to 95 years. rspiro returns NA above 95 years for all
#   three equations. Comparisons use participants with predictions under all three.
#
# Inputs : 00_local_data/analysis_cohort.rds, 00_local_data/qc_metrics.rds (from 04)
# Outputs: 06_reference_equations/*.csv, including healthy_subset_size_by_site.csv and
#   healthy_subset_zscores_by_equation_and_site.csv (calibration of each equation in a
#   healthy subset defined as in the reference-equation literature; AE-05)
# =============================================================================

source("R/00_config.R")
cat("\n>>> 06 REFERENCE EQUATION COMPARISON\n")

cohort <- readRDS(file.path(local_dir, "analysis_cohort.rds"))
age <- as.numeric(cohort$age); ht <- as.numeric(cohort$height); g <- rspiro_gender(cohort$sex)

eq <- list(
  NHANES3_AA = list(
    pred = function(p) pred_NHANES3(age, ht, g, 2, param = p),
    lln  = function(p) LLN_NHANES3(age, ht, g, 2, param = p),
    z    = function(...) zscore_NHANES3(age, ht, g, 2, ...)),
  GLI2012_AA = list(
    pred = function(p) suppressWarnings(pred_GLI(age, ht, g, 2, param = p)),
    lln  = function(p) suppressWarnings(LLN_GLI(age, ht, g, 2, param = p)),
    z    = function(...) suppressWarnings(zscore_GLI(age, ht, g, 2, ...))),
  GLI_Global = list(
    pred = function(p) suppressWarnings(pred_GLIgl(age, ht, g, param = p)),
    lln  = function(p) suppressWarnings(LLN_GLIgl(age, ht, g, param = p)),
    z    = function(...) suppressWarnings(zscore_GLIgl(age, ht, g, ...)))
)

d <- cohort
for (e in names(eq)) {
  f <- eq[[e]]
  d[[paste0("pred_fev1_", e)]]  <- f$pred("FEV1")
  d[[paste0("pred_fvc_", e)]]   <- f$pred("FVC")
  d[[paste0("pred_ratio_", e)]] <- f$pred("FEV1FVC")
  d[[paste0("lln_fev1_", e)]]   <- f$lln("FEV1")
  d[[paste0("lln_fvc_", e)]]    <- f$lln("FVC")
  d[[paste0("lln_ratio_", e)]]  <- f$lln("FEV1FVC")
  d[[paste0("z_fev1_", e)]]     <- f$z(FEV1 = d$fev1)
  d[[paste0("z_fvc_", e)]]      <- f$z(FVC = d$fvc)
  d[[paste0("z_ratio_", e)]]    <- f$z(FEV1FVC = d$fev1_fvc)
  pct_fvc <- 100 * d$fvc / d[[paste0("pred_fvc_", e)]]
  lln_r <- d[[paste0("lln_ratio_", e)]]; lln_f <- d[[paste0("lln_fvc_", e)]]
  d[[paste0("obstruction_lln_", e)]]       <- as.integer(d$fev1_fvc < lln_r)
  d[[paste0("low_fvc_pct80_", e)]]         <- as.integer(d$fev1_fvc >= 0.70 & pct_fvc < 80)
  d[[paste0("low_fvc_lln_any_", e)]]       <- as.integer(d$fvc < lln_f)
  d[[paste0("low_fvc_lln_preserved_", e)]] <- as.integer(d$fvc < lln_f & d$fev1_fvc >= lln_r)
}

# ---- Age validity and common comparison sample -------------------------------
pred_cols <- grep("^pred_fvc_", names(d), value = TRUE)
d$common <- complete.cases(d[, pred_cols])
age_tab <- d %>% group_by(site) %>%
  summarise(n = n(), age_over_80_nhanes_extrapolated = sum(age > 80),
            age_over_95_no_gli_prediction = sum(age > 95), in_common_sample = sum(common)) %>%
  bind_rows(summarise(., site = "Overall", across(where(is.numeric), sum)))
print(age_tab)
write_out(age_tab, "06_reference_equations", "age_validity_by_site.csv")
dc <- d %>% filter(common)
dm <- dc %>% filter(qc_150ml)   # main analytical sample (ATS/ERS 150 mL criterion)

# ---- Predicted values, LLNs and % predicted under each equation ----------------
# PEF has a reference equation in NHANES III only (GLI-2012 and GLI-Global do not
# cover PEF); NHANES III predicts PEF in L/s, converted to L/min to match the measurement.
dc$pred_pef_NHANES3_AA <- 60 * pred_NHANES3(as.numeric(dc$age), as.numeric(dc$height), rspiro_gender(dc$sex), 2, param = "PEF")
dc$lln_pef_NHANES3_AA  <- 60 * LLN_NHANES3(as.numeric(dc$age), as.numeric(dc$height), rspiro_gender(dc$sex), 2, param = "PEF")
for (e in names(eq)) {
  dc[[paste0("pctpred_fev1_", e)]] <- 100 * dc$fev1 / dc[[paste0("pred_fev1_", e)]]
  dc[[paste0("pctpred_fvc_", e)]]  <- 100 * dc$fvc / dc[[paste0("pred_fvc_", e)]]
}
dc$pctpred_pef_NHANES3_AA <- 100 * as.numeric(dc$pef) / dc$pred_pef_NHANES3_AA
pv_measures <- c(pred_fev1 = "Predicted FEV1 (L)", pred_fvc = "Predicted FVC (L)",
                 pred_ratio = "Predicted FEV1/FVC", pred_pef = "Predicted PEF (L/min)",
                 lln_fev1 = "LLN FEV1 (L)", lln_fvc = "LLN FVC (L)", lln_ratio = "LLN FEV1/FVC",
                 lln_pef = "LLN PEF (L/min)", pctpred_fev1 = "FEV1 % predicted",
                 pctpred_fvc = "FVC % predicted", pctpred_pef = "PEF % predicted")
pv <- bind_rows(lapply(names(eq), function(e) bind_rows(lapply(names(pv_measures), function(m) {
  col <- paste0(m, "_", e)
  if (!col %in% names(dc)) return(NULL)
  bind_rows(dc, dc %>% mutate(site = "Overall")) %>% group_by(site) %>%
    summarise(n = sum(!is.na(.data[[col]])), mean = mean(.data[[col]], na.rm = TRUE), sd = sd(.data[[col]], na.rm = TRUE),
              median = median(.data[[col]], na.rm = TRUE), q1 = quantile(.data[[col]], 0.25, na.rm = TRUE),
              q3 = quantile(.data[[col]], 0.75, na.rm = TRUE),
              min = min(.data[[col]], na.rm = TRUE), max = max(.data[[col]], na.rm = TRUE), .groups = "drop") %>%
    mutate(equation = e, measure = pv_measures[[m]])
})))) %>%
  mutate(across(c(mean, sd, median, q1, q3, min, max), ~ round(.x, 3))) %>%
  select(equation, measure, site, everything())
print(pv %>% filter(site == "Overall") %>% select(equation, measure, n, mean, sd), n = 40)
write_out(pv, "06_reference_equations", "predicted_values_by_equation_and_site.csv")

# ---- Shift in predicted values relative to NHANES III ------------------------
shift <- bind_rows(lapply(c("GLI2012_AA", "GLI_Global"), function(e) {
  dc %>% mutate(sex_label = ifelse(sex == "1", "Men", "Women")) %>%
    group_by(sex_label) %>%
    summarise(
      pred_fev1_diff_L = mean(.data[[paste0("pred_fev1_", e)]] - pred_fev1_NHANES3_AA),
      pred_fvc_diff_L  = mean(.data[[paste0("pred_fvc_", e)]] - pred_fvc_NHANES3_AA),
      lln_fvc_diff_L   = mean(.data[[paste0("lln_fvc_", e)]] - lln_fvc_NHANES3_AA),
      lln_ratio_diff   = mean(.data[[paste0("lln_ratio_", e)]] - lln_ratio_NHANES3_AA)) %>%
    mutate(equation = e, across(where(is.numeric), ~ round(.x, 3)))
})) %>% select(equation, everything())
write_out(shift, "06_reference_equations", "predicted_value_shift_vs_nhanes3.csv")

zsum <- bind_rows(lapply(names(eq), function(e) {
  dc %>% group_by(site) %>%
    summarise(z_fev1_mean = mean(.data[[paste0("z_fev1_", e)]]),
              z_fvc_mean = mean(.data[[paste0("z_fvc_", e)]]),
              z_ratio_mean = mean(.data[[paste0("z_ratio_", e)]])) %>%
    mutate(equation = e, across(where(is.numeric), ~ round(.x, 2)))
})) %>% select(equation, everything())
write_out(zsum, "06_reference_equations", "mean_zscores_by_site.csv")

# ---- Prevalence under each definition and equation ---------------------------
outcomes <- c("obstruction_fixed",
              unlist(lapply(names(eq), function(e) paste0(c("obstruction_lln_", "low_fvc_pct80_",
                                                           "low_fvc_lln_any_", "low_fvc_lln_preserved_"), e))))
prev <- prevalence_table(dm, outcomes)
print(prev %>% filter(group == "Overall"))
write_out(prev, "06_reference_equations", "prevalence_by_definition_equation_site.csv")

# ---- R2-01: fixed ratio versus LLN for airflow obstruction --------------------
fixed_vs_lln <- bind_rows(lapply(names(eq), function(e) {
  cohen_kappa(dm$obstruction_fixed, dm[[paste0("obstruction_lln_", e)]]) %>%
    mutate(equation = e, comparison = "Fixed ratio (a) vs LLN (b)")
}))
write_out(fixed_vs_lln, "06_reference_equations", "obstruction_fixed_vs_lln_agreement.csv")

# ---- AE-05: reclassification relative to GLI-Global (main sample) ----------------
# a1_b0 + a0_b1 = participants who change category between GLI-Global and the other equation
recl <- bind_rows(lapply(c("obstruction_lln_", "low_fvc_pct80_", "low_fvc_lln_any_", "low_fvc_lln_preserved_"), function(o) {
  bind_rows(lapply(c("NHANES3_AA", "GLI2012_AA"), function(e) {
    cohen_kappa(dm[[paste0(o, "GLI_Global")]], dm[[paste0(o, e)]]) %>%
      mutate(outcome = sub("_$", "", o), comparison = paste("GLI_Global (a) vs", e, "(b)"),
             n_changed = a1_b0 + a0_b1)
  }))
})) %>% select(outcome, comparison, everything())
write_out(recl, "06_reference_equations", "reclassification_between_equations.csv")

# ---- R2-02: cross-classification of obstruction and low FVC (LLN) ------------
cross <- bind_rows(lapply(names(eq), function(e) {
  o <- dm[[paste0("obstruction_lln_", e)]]; f <- dm[[paste0("low_fvc_lln_any_", e)]]
  pattern <- case_when(o == 0 & f == 0 ~ "Neither", o == 1 & f == 0 ~ "Obstruction only",
                       o == 0 & f == 1 ~ "Low FVC only", TRUE ~ "Obstruction and low FVC")
  category_by_site(dm %>% mutate(pattern = pattern), "pattern") %>% mutate(equation = e)
})) %>% select(equation, everything())
write_out(cross, "06_reference_equations", "obstruction_by_low_fvc_lln.csv")

# ---- Prevalence by QC rule, definition and equation (one table) ----------------
# Rows: existing QC (250 mL rule, all participants) and the ATS/ERS 150 mL repeatability
# criterion (script 04). Columns: every COPD and lung restriction definition under each
# equation. Cells are n (%), with N per QC rule.
qc_flags <- readRDS(file.path(local_dir, "qc_metrics.rds")) %>% select(study_id, ats2019_150)
dq <- dc %>% left_join(qc_flags, by = "study_id")
qc_rules <- list("Existing QC (250 mL)" = rep(TRUE, nrow(dq)), "ATS/ERS 150 mL" = dq$ats2019_150 %in% TRUE)
def_cols <- c("obstruction_fixed",
              unlist(lapply(names(eq), function(e) paste0(c("obstruction_lln_", "low_fvc_pct80_", "low_fvc_lln_any_",
                                                           "low_fvc_lln_preserved_"), e))))
qc_def <- bind_rows(lapply(names(qc_rules), function(r) {
  x <- dq[qc_rules[[r]], ]
  bind_rows(x, x %>% mutate(site = "Overall")) %>% group_by(site) %>%
    summarise(N = n(), across(all_of(def_cols), ~ sum(.x == 1, na.rm = TRUE)), .groups = "drop") %>%
    mutate(qc_rule = r)
})) %>% select(qc_rule, site, N, everything())
print(qc_def %>% filter(site == "Overall"))
write_out(qc_def, "06_reference_equations", "prevalence_by_qc_rule_definition_equation.csv")

# ---- Full sensitivity grid: QC rule (250, 150 mL) x reference equation ----------
# Every result of the main analysis is repeated in each of the six combinations; the
# main analysis is the 250 mL / NHANES III African American cell.
# GOLD stage among participants with FEV1/FVC < 0.70 uses FEV1 % predicted from each equation.
for (e in names(eq)) {
  pp <- 100 * dq$fev1 / dq[[paste0("pred_fev1_", e)]]
  dq[[paste0("gold_", e)]] <- ifelse(dq$obstruction_fixed != 1, "No obstruction",
                              ifelse(pp >= 80, "GOLD 1", ifelse(pp >= 50, "GOLD 2", ifelse(pp >= 30, "GOLD 3", "GOLD 4"))))
}
grid_prev <- bind_rows(lapply(names(qc_rules), function(r) bind_rows(lapply(names(eq), function(e) {
  x <- dq[qc_rules[[r]], ] %>%
    mutate(gold = .data[[paste0("gold_", e)]],
           copd_fixed = obstruction_fixed,
           copd_lln = .data[[paste0("obstruction_lln_", e)]],
           restriction_pct80 = .data[[paste0("low_fvc_pct80_", e)]],
           fvc_lln = .data[[paste0("low_fvc_lln_any_", e)]],
           fvc_lln_preserved = .data[[paste0("low_fvc_lln_preserved_", e)]],
           gold_1 = as.integer(gold == "GOLD 1"), gold_2 = as.integer(gold == "GOLD 2"),
           gold_3 = as.integer(gold == "GOLD 3"), gold_4 = as.integer(gold == "GOLD 4"),
           gold_2plus = as.integer(gold %in% c("GOLD 2", "GOLD 3", "GOLD 4")))
  bind_rows(x, x %>% mutate(site = "Overall")) %>% group_by(site) %>%
    summarise(N = n(), across(c(copd_fixed, copd_lln, gold_1, gold_2, gold_3, gold_4, gold_2plus,
                                restriction_pct80, fvc_lln, fvc_lln_preserved), ~ sum(.x == 1, na.rm = TRUE)),
              .groups = "drop") %>%
    mutate(qc_rule = r, equation = e)
})))) %>% select(qc_rule, equation, site, N, everything())
print(grid_prev %>% filter(site == "Overall"), width = Inf)
write_out(grid_prev, "06_reference_equations", "grid_prevalence_by_qc_rule_and_equation.csv")

# ---- Calibration of each equation in a healthy subset ----------------------------
# Healthy subset, following the reference-equation literature:
#   Hankinson 1999 (NHANES III): asymptomatic lifelong non-smokers; excluded wheeze,
#     persistent cough, persistent phlegm, shortness of breath, and doctor-diagnosed
#     asthma, chronic bronchitis or emphysema.
#   Smith 2020 (South Africa, GLI-2012 'Other'): excluded acutely unwell participants,
#     previous respiratory, cardiac or neuromuscular disease, past or current smokers.
#   Banze/Calderwood 2025 (Mozambique, Tanzania, Zimbabwe): excluded prior or current TB.
# Each criterion must be recorded as No (code 0); Yes, don't know (9), missing (-999)
# or blank excludes the participant. Hypertension, diabetes, CKD, HIV and solid fuel
# are not exclusions in these studies and are not used here. Participants are not
# selected on spirometry and no z-score outliers are removed, so every equation and
# measure is assessed on the same participants.
crit_vars <- c("resp_cough", "resp_mucus", "resp_wheezing_whistling", "resp_breath_shortness",
               "resp_breath_shortness_ever", "resp_breath_too_short", "resp_asthma_diagnosed",
               "resp_inhaled_medication", "resp_copd_suffer___0", "resp_copd_suffer___1",
               "resp_copd_suffer___2", "resp_copd_suffer___3", "resp_copd_suffer___9",
               "rspe_tb_diagnosed", "rspe_infection___0", "rspe_infection___1", "rspe_infection___2",
               "rspe_infection___3", "rspe_infection___4", "carf_heartattack", "carf_angina",
               "carf_congestiv_heart_fail", "anth_weight")
w2_hdr <- names(data.table::fread(files$wave2_main, nrows = 0))
miss <- setdiff(crit_vars, w2_hdr)
if (length(miss)) stop("awigen2_main_data.csv lacks healthy-subset variables: ", paste(miss, collapse = ", "))
w2h <- data.table::fread(files$wave2_main, select = c("study_id", crit_vars), colClasses = "character") %>%
  as.data.frame() %>% mutate(study_id = std_id(study_id)) %>% distinct(study_id, .keep_all = TRUE)
dq <- dq %>% mutate(study_id_std = std_id(study_id)) %>%
  left_join(w2h, by = c("study_id_std" = "study_id"), suffix = c("", ".w2")) %>% select(-study_id_std)

is0 <- function(x) as.character(x) %in% "0"
is1 <- function(x) as.character(x) %in% "1"
dq <- dq %>% mutate(
  h_never_smoked = is0(tobacco_use),
  h_no_symptoms  = is0(resp_cough) & is0(resp_mucus) & is0(resp_wheezing_whistling) &
                   is0(resp_breath_shortness) & is0(resp_breath_shortness_ever) & is0(resp_breath_too_short),
  h_no_resp_dx   = is0(resp_asthma_diagnosed) & is0(resp_inhaled_medication) & is1(resp_copd_suffer___0) &
                   is0(resp_copd_suffer___1) & is0(resp_copd_suffer___2) & is0(resp_copd_suffer___3) &
                   is0(resp_copd_suffer___9),
  h_no_tb        = is0(tb) & !is1(rspe_tb_diagnosed),
  h_no_cardiac   = is0(cardio_current) & is0(carf_heartattack) & is0(carf_angina) & is0(carf_congestiv_heart_fail),
  h_not_acute    = is1(rspe_infection___0) & is0(rspe_infection___1) & is0(rspe_infection___2) &
                   is0(rspe_infection___3) & is0(rspe_infection___4),
  healthy = h_never_smoked & h_no_symptoms & h_no_resp_dx & h_no_tb & h_no_cardiac & h_not_acute,
  bmi = suppressWarnings(as.numeric(anth_weight)) / as.numeric(height)^2,
  bmi = ifelse(bmi > 10 & bmi < 80, bmi, NA))

healthy_n <- bind_rows(lapply(names(qc_rules), function(r) {
  x <- dq[qc_rules[[r]], ]
  bind_rows(x, x %>% mutate(site = "Overall")) %>% group_by(site) %>%
    summarise(N_cohort = n(), never_smoked = sum(h_never_smoked), no_respiratory_symptoms = sum(h_no_symptoms),
              no_respiratory_diagnosis_or_inhaler = sum(h_no_resp_dx), no_tb = sum(h_no_tb),
              no_cardiac_disease = sum(h_no_cardiac), no_acute_infection = sum(h_not_acute),
              N_healthy = sum(healthy),
              bmi_mean_healthy = round(mean(bmi[healthy], na.rm = TRUE), 1),
              bmi_sd_healthy = round(sd(bmi[healthy], na.rm = TRUE), 1),
              bmi_lt18.5_healthy = sum(bmi[healthy] < 18.5, na.rm = TRUE),
              bmi_ge30_healthy = sum(bmi[healthy] >= 30, na.rm = TRUE), .groups = "drop") %>%
    mutate(qc_rule = r)
})) %>% select(qc_rule, everything())
print(healthy_n, width = Inf)
write_out(healthy_n, "06_reference_equations", "healthy_subset_size_by_site.csv")

healthy_z <- bind_rows(lapply(names(qc_rules), function(r) bind_rows(lapply(names(eq), function(e) {
  x <- dq[qc_rules[[r]] & dq$healthy, ]
  bind_rows(lapply(c(FEV1 = "fev1", FVC = "fvc", `FEV1/FVC` = "ratio"), function(m) {
    z <- paste0("z_", m, "_", e)
    x$zz <- x[[z]]
    bind_rows(x, x %>% mutate(site = "Overall")) %>% group_by(site) %>%
      summarise(N = sum(!is.na(zz)), z_mean = mean(zz, na.rm = TRUE),
                z_sd = sd(zz, na.rm = TRUE), below_lln_n = sum(zz < -1.645, na.rm = TRUE),
                .groups = "drop") %>%
      mutate(measure = m)
  }), .id = "measure_label") %>% mutate(qc_rule = r, equation = e)
})))) %>%
  mutate(below_lln_pct = round(100 * below_lln_n / N, 1), across(c(z_mean, z_sd), ~ round(.x, 2))) %>%
  select(qc_rule, equation, measure = measure_label, site, N, z_mean, z_sd, below_lln_n, below_lln_pct)
print(healthy_z %>% filter(qc_rule == names(qc_rules)[1]), n = Inf)
write_out(healthy_z, "06_reference_equations", "healthy_subset_zscores_by_equation_and_site.csv")

grid_models <- bind_rows(lapply(names(qc_rules), function(r) {
  x <- dq[qc_rules[[r]], ]
  # Outcomes that do not depend on the equation: once per QC rule
  base_md <- prepare_model_data(x)
  lin <- bind_rows(lapply(c("fev1", "fvc", "fev1_fvc"), function(o) fit_exposure_models(base_md, o, "linear")),
                   fit_exposure_models(base_md, "obstruction_fixed", "logistic")) %>%
    mutate(qc_rule = r, equation = "Not equation-dependent")
  eqm <- bind_rows(lapply(names(eq), function(e) {
    md <- x %>% mutate(obstruction_lln = .data[[paste0("obstruction_lln_", e)]],
                       low_fvc_pct80 = .data[[paste0("low_fvc_pct80_", e)]],
                       low_fvc_lln_any = .data[[paste0("low_fvc_lln_any_", e)]],
                       low_fvc_lln_preserved = .data[[paste0("low_fvc_lln_preserved_", e)]]) %>%
      prepare_model_data()
    bind_rows(lapply(c("obstruction_lln", "low_fvc_pct80", "low_fvc_lln_any", "low_fvc_lln_preserved"),
                     function(o) fit_exposure_models(md, o, "logistic"))) %>%
      mutate(qc_rule = r, equation = e)
  }))
  bind_rows(lin, eqm)
})) %>% select(qc_rule, equation, everything())
write_out(grid_models, "06_reference_equations", "grid_models_by_qc_rule_and_equation.csv")

# ---- Replication of effect sizes between QC rules (requested by Jing Chen) ----------
# For each outcome separately (and each equation for equation-dependent outcomes), the
# effect sizes of every term (age, height, sex, smoking status, SES quintile, study site
# and each exposure; all adjusted for the base covariates) under the existing QC
# (250 mL rule) are regressed on those under the ATS/ERS 150 mL criterion, with the
# intercept constrained to zero, and in the reverse direction. Each slope is tested
# against 1. Logistic estimates are on the log OR scale. Outcomes are never combined.
rep_pairs <- grid_models %>%
  mutate(beta = estimate, beta = replace(beta, type == "logistic", log(estimate[type == "logistic"])),
         lo = ci_low, lo = replace(lo, type == "logistic", log(ci_low[type == "logistic"])),
         hi = ci_high, hi = replace(hi, type == "logistic", log(ci_high[type == "logistic"])),
         qc = ifelse(qc_rule == "ATS/ERS 150 mL", "150", "250")) %>%
  select(equation, outcome, type, term, qc, estimate, ci_low, ci_high, beta) %>%
  tidyr::pivot_wider(names_from = qc, values_from = c(estimate, ci_low, ci_high, beta)) %>%
  filter(is.finite(beta_150), is.finite(beta_250))
write_out(rep_pairs, "06_reference_equations", "effect_size_pairs_250_vs_150.csv")

fit_slope <- function(y, xx) {
  f <- lm(y ~ 0 + xx); b <- unname(coef(f)); se <- unname(sqrt(diag(vcov(f)))); t <- qt(0.975, f$df.residual)
  c(slope = b, lo = b - t * se, hi = b + t * se, p = 2 * pt(-abs((b - 1) / se), f$df.residual),
    p_gt0 = pt(b / se, f$df.residual, lower.tail = FALSE),   # one-sided, slope > 0
    r2 = summary(f)$r.squared)
}
rep_test <- rep_pairs %>% group_by(equation, outcome, type) %>% group_modify(function(x, k) {
  a <- fit_slope(x$beta_250, x$beta_150); r <- fit_slope(x$beta_150, x$beta_250)
  data.frame(n_estimates = nrow(x),
             slope = a[["slope"]], ci_low = a[["lo"]], ci_high = a[["hi"]], p_slope_vs_1 = a[["p"]],
             p_slope_gt_0 = a[["p_gt0"]],
             slope_reverse = r[["slope"]], ci_low_reverse = r[["lo"]], ci_high_reverse = r[["hi"]],
             p_slope_vs_1_reverse = r[["p"]], p_slope_gt_0_reverse = r[["p_gt0"]], r_squared = a[["r2"]])
}) %>% ungroup()
print(as.data.frame(rep_test))
write_out(rep_test, "06_reference_equations", "effect_size_replication_250_vs_150.csv")

# ---- AE-05: associations and site differences under each equation ------------
models <- bind_rows(lapply(names(eq), function(e) {
  md <- dm %>% mutate(obstruction_lln = .data[[paste0("obstruction_lln_", e)]],
                      low_fvc_lln_preserved = .data[[paste0("low_fvc_lln_preserved_", e)]],
                      low_fvc_pct80 = .data[[paste0("low_fvc_pct80_", e)]]) %>%
    prepare_model_data()
  bind_rows(
    fit_exposure_models(md, "obstruction_lln", "logistic"),
    fit_exposure_models(md, "low_fvc_lln_preserved", "logistic"),
    fit_exposure_models(md, "low_fvc_pct80", "logistic")
  ) %>% mutate(equation = e)
})) %>% select(equation, everything())
write_out(models, "06_reference_equations", "models_by_equation.csv")

wide <- models %>%
  mutate(cell = paste0(estimate_ci, " [n=", n_model, "]")) %>%
  select(equation, outcome, model, term, cell) %>%
  tidyr::pivot_wider(names_from = equation, values_from = cell)
write_out(wide, "06_reference_equations", "models_side_by_side.csv")

saveRDS(d %>% select(study_id, common, starts_with("obstruction_lln_"), starts_with("low_fvc_")),
        file.path(local_dir, "reference_equation_outcomes.rds"))
cat(">>> 06 done\n")
