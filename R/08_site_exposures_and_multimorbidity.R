# =============================================================================
# 08_site_exposures_and_multimorbidity.R
#   (a) Distribution and missingness of every model exposure by site
#   (b) Whether the site distribution of prior TB accounts for site differences
#       in airflow obstruction and restrictive spirometric pattern (site ORs with and without TB, same N)
#   (c) Number and combinations of concurrent conditions among participants with
#       and without airflow obstruction and restrictive spirometric pattern
# Main analysis: ATS/ERS 150 mL sample, GLI-Global LLN definitions (00_config.R)
#
# Reviewer comments: R2-08 and R1-05 (site-level exposures, SES, solid fuel),
#   R2-07 (prior TB and site differences), R1-02 (multimorbidity counts)
# Conditions counted: prior TB, diabetes, CVD, hypertension, CKD and HIV
#   (corrected HIV coding from script 01).
#
# Inputs : 00_local_data/analysis_cohort.rds
# Outputs: 08_site_exposures/*.csv
# =============================================================================

source("R/00_config.R")
cat("\n>>> 08 SITE EXPOSURES AND MULTIMORBIDITY\n")

# Main analysis sample (ATS/ERS 150 mL criterion); hiv_status is the corrected coding
cohort <- readRDS(file.path(local_dir, "analysis_cohort.rds")) %>% filter(qc_150ml)

# ---- (a) Exposures by site ----------------------------------------------------
vars <- c("tobacco_use", "ses_quintile", "solid_fuel_exposure", conditions)
expo <- bind_rows(lapply(vars, function(v) category_by_site(cohort, v)))
write_out(expo, "08_site_exposures", "exposures_by_site.csv")

# ---- (b) Prior TB and site differences ---------------------------------------
tb_prev <- prevalence_table(cohort %>% mutate(tb = as.integer(as.character(tb))), "tb")
write_out(tb_prev, "08_site_exposures", "prior_tb_by_site.csv")

tb_outcome <- cohort %>% filter(!is.na(tb)) %>%
  group_by(site, tb) %>%
  summarise(n = n(), airflow_obstruction_pct = round(100 * mean(airflow_obstruction, na.rm = TRUE), 1),
            lung_restriction_pct = round(100 * mean(lung_restriction, na.rm = TRUE), 1))
write_out(tb_outcome, "08_site_exposures", "outcomes_by_site_and_tb.csv")

md <- prepare_model_data(cohort %>% filter(!is.na(tb)))
site_attenuation <- bind_rows(lapply(primary_outcomes, function(o) {
  base_terms <- c(base_covariates[base_covariates != "height"], "height_dm")
  f0 <- glm(as.formula(paste(o, "~", paste(base_terms, collapse = " + "))), data = md, family = binomial())
  f1 <- update(f0, . ~ . + tb)
  t0 <- tidy_fit(f0, "logistic") %>% filter(startsWith(term, "gene_site")) %>% mutate(model = "Base model")
  t1 <- tidy_fit(f1, "logistic") %>% filter(startsWith(term, "gene_site")) %>% mutate(model = "Base model + prior TB")
  bind_rows(t0, t1) %>% mutate(outcome = o, site = site_name(sub("gene_site", "", term)))
})) %>%
  group_by(outcome, term) %>%
  mutate(base_log_or = log(estimate[model == "Base model"]),
         # percentage change is undefined when the base OR is close to 1 (|log OR| < 0.1)
         pct_change_log_or = ifelse(abs(base_log_or) < 0.1, NA_real_,
                                    round(100 * (log(estimate) - base_log_or) / base_log_or, 1))) %>%
  ungroup() %>%
  mutate(estimate_ci = format_estimate(estimate, ci_low, ci_high, "logistic")) %>%
  select(outcome, site, model, n_model, estimate_ci, pct_change_log_or)
print(site_attenuation)
write_out(site_attenuation, "08_site_exposures", "site_or_with_and_without_tb.csv")

# ---- (c) Multimorbidity -------------------------------------------------------
cond_use <- c("tb", "diabetes", "cardio_current", "hypertension", "ckd", "hiv_status")
cond_labels <- c(tb = "Prior TB", diabetes = "Diabetes", cardio_current = "CVD",
                 hypertension = "Hypertension", ckd = "CKD", hiv_status = "HIV")
cm <- as.data.frame(lapply(cohort[cond_use], function(x) as.integer(as.character(x))))
cohort$n_conditions <- rowSums(cm == 1, na.rm = TRUE)
cohort$n_conditions_missing <- rowSums(is.na(cm))
cohort$combination <- apply(cm, 1, function(r) {
  pos <- cond_labels[cond_use][which(r == 1)]
  if (length(pos) == 0) "None" else paste(pos, collapse = " + ")
})

# Condition counts: (i) all six conditions, participants with all six known;
# (ii) five conditions without HIV (HIV was tested only in a subset), participants with all five known.
# Unknown conditions are never counted as absent.
five <- setdiff(cond_use, "hiv_status")
cohort$n_conditions_6_complete <- ifelse(cohort$n_conditions_missing == 0, cohort$n_conditions, NA)
cohort$n_conditions_5_complete <- ifelse(rowSums(is.na(cm[five])) == 0, rowSums(cm[five] == 1, na.rm = TRUE), NA)
mm <- bind_rows(lapply(primary_outcomes, function(o) {
  bind_rows(lapply(c(six_conditions_complete = "n_conditions_6_complete",
                     five_conditions_without_hiv_complete = "n_conditions_5_complete"), function(cnt) {
    cohort %>% filter(!is.na(.data[[cnt]]), !is.na(.data[[o]])) %>%
      mutate(status = ifelse(.data[[o]] == 1, "Yes", "No"),
             conditions = cut(.data[[cnt]], c(-Inf, 0, 1, 2, Inf), labels = c("0", "1", "2", "3 or more"))) %>%
      count(status, conditions) %>%
      group_by(status) %>% mutate(n_group = sum(n), pct = round(100 * n / sum(n), 1)) %>% ungroup() %>%
      mutate(count_definition = cnt)
  }), .id = "count_set") %>% mutate(outcome = o)
})) %>% select(outcome, count_set, everything(), -count_definition)
write_out(mm, "08_site_exposures", "condition_count_by_outcome.csv")

combos <- bind_rows(lapply(primary_outcomes, function(o) {
  cohort %>% filter(.data[[o]] %in% 1, n_conditions_missing == 0) %>% count(combination, sort = TRUE) %>%
    mutate(pct = round(100 * n / sum(n), 1), outcome = o) %>% slice_head(n = 10)
})) %>% select(outcome, everything())
write_out(combos, "08_site_exposures", "top_condition_combinations.csv")

# Five-condition combinations (prior TB, diabetes, CVD, hypertension, CKD) among
# participants with all five known, by outcome status, for the multimorbidity table
# in script 10. HIV is excluded because testing was optional at the South African
# sites and was not offered in Burkina Faso.
k5 <- rowSums(is.na(cm[five])) == 0
cohort$combination_5 <- ifelse(k5, apply(cm[five], 1, function(r) {
  pos <- cond_labels[five][which(r == 1)]
  if (length(pos) == 0) "None" else paste(pos, collapse = " + ")
}), NA_character_)
combos5 <- bind_rows(lapply(primary_outcomes, function(o) {
  cohort %>% filter(k5, !is.na(.data[[o]])) %>%
    mutate(status = ifelse(.data[[o]] == 1, "Yes", "No")) %>%
    count(status, combination_5) %>%
    group_by(status) %>% mutate(n_group = sum(n)) %>% ungroup() %>% mutate(outcome = o)
})) %>% select(outcome, status, combination = combination_5, n, n_group)
write_out(combos5, "08_site_exposures", "condition_combinations_five_by_outcome.csv")

# Each clinical condition by outcome status, among participants with all five known
# (multimorbidity table in script 10; participants can have more than one condition)
cond5 <- bind_rows(lapply(primary_outcomes, function(o) {
  k <- k5 & !is.na(cohort[[o]])
  bind_rows(lapply(c("Yes", "No"), function(st) {
    g <- k & (cohort[[o]] == 1) == (st == "Yes")
    data.frame(outcome = o, status = st, condition = cond_labels[five],
               n = sapply(five, function(cc) sum(cm[[cc]][g] == 1)), n_group = sum(g))
  }))
}))
write_out(cond5, "08_site_exposures", "conditions_five_by_outcome.csv")

# Multimorbidity table (script 10), available-case: every participant of the main
# analysis sample is used for what their data establish. Each condition uses the
# participants with that condition known. "At least one condition" is yes when any
# known condition is present and no when all five are known and absent; participants
# with no known condition present and at least one unknown are not classifiable.
any_yes <- rowSums(cm[five] == 1, na.rm = TRUE) > 0
all_no <- rowSums(is.na(cm[five])) == 0 & !any_yes
mm_ac <- bind_rows(lapply(primary_outcomes, function(o) {
  bind_rows(lapply(c("Yes", "No"), function(st) {
    g <- !is.na(cohort[[o]]) & (cohort[[o]] == 1) == (st == "Yes")
    bind_rows(
      data.frame(row = "At least one clinical condition", n = sum(any_yes & g), N = sum(g)),
      data.frame(row = "Not classifiable", n = sum(g & !any_yes & !all_no), N = sum(g)),
      data.frame(row = cond_labels[five],
                 n = sapply(five, function(cc) sum(g & cm[[cc]] %in% 1)),
                 N = sapply(five, function(cc) sum(g & !is.na(cm[[cc]])))))
  }), .id = NULL) %>% mutate(outcome = o, status = rep(c("Yes", "No"), each = 7))
})) %>% select(outcome, status, row, n, N)
write_out(mm_ac, "08_site_exposures", "multimorbidity_available_case_by_outcome.csv")

# HIV infection by outcome status at the South African sites, among participants with
# known HIV status (reported in the note of the multimorbidity table)
hiv_sa <- bind_rows(lapply(primary_outcomes, function(o) {
  cohort %>% filter(site_name(gene_site) != "Nanoro", !is.na(hiv_status), !is.na(.data[[o]])) %>%
    mutate(status = ifelse(.data[[o]] == 1, "Yes", "No"), hiv = as.integer(as.character(hiv_status))) %>%
    group_by(status) %>% summarise(n_hiv = sum(hiv == 1), n_known = n(), .groups = "drop") %>%
    mutate(outcome = o)
})) %>% select(outcome, status, n_hiv, n_known)
write_out(hiv_sa, "08_site_exposures", "hiv_by_outcome_south_african_sites.csv")

missing_conditions <- cohort %>% count(n_conditions_missing) %>% mutate(pct = round(100 * n / sum(n), 1))
write_out(missing_conditions, "08_site_exposures", "conditions_missing_per_participant.csv")
cat(">>> 08 done\n")
