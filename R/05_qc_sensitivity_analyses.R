# =============================================================================
# 05_qc_sensitivity_analyses.R
# Compares prevalence and the main associations between the primary sample (ATS/ERS
# 150 mL criterion) and the 250 mL rule (sensitivity), as the editor requested (comment 4).
# Outcomes: airflow obstruction and restrictive spirometric pattern under GLI-Global (00_config.R).
#   Main               : published analytical sample (250 mL rule), N = 1,619
#   ATS_ERS_2019_150mL : >= 2 acceptable blows with the two largest acceptable FEV1
#                        and FVC each within 150 mL (ATS/ERS 2019 grades A and B)
# Values are unchanged; only the sample is restricted.
#
# Reviewer comments: AE-04 (150 mL sensitivity, who is excluded by site), R2-04
# Inputs : 00_local_data/analysis_cohort.rds, 00_local_data/qc_metrics.rds
# Outputs: 00_local_data/analysis_cohort_250.rds/.csv and analysis_cohort_150.rds/.csv;
#          05_qc_sensitivity/*.csv
# =============================================================================

source("R/00_config.R")
cat("\n>>> 05 QC SENSITIVITY ANALYSES\n")

cohort <- readRDS(file.path(local_dir, "analysis_cohort.rds"))
qc <- readRDS(file.path(local_dir, "qc_metrics.rds"))
d <- cohort %>% left_join(qc %>% select(study_id, n_acceptable, ats2019_150), by = "study_id") %>%
  mutate(in_main = TRUE,
         in_s1_grade_a_c2 = quality_grade %in% c("A", "B", "C", "C2"),
         in_s2_ats2019_150 = ats2019_150 %in% TRUE,
         in_s3_grade_ab = quality_grade %in% c("A", "B"))

# ---- The two analysis datasets (identical columns) ------------------------------
# analysis_cohort_250: existing QC (250 mL rule), N = 1,619
# analysis_cohort_150: ATS/ERS 150 mL repeatability criterion, N = 1,060
# Both carry every variable of the main analysis plus COPD and restrictive spirometric pattern under
# the fixed ratio, NHANES III African American, GLI-2012 African American and GLI-Global.
# Participant-level: saved to 00_local_data only (never shared).
full <- add_reference_equations(d %>% select(-starts_with("in_s"), -in_main)) %>%
  mutate(qc_150ml = ats2019_150 %in% TRUE)
# The recalculated NHANES III outcomes must reproduce the main-analysis outcomes
check_equal(sum(full$copd_fixed != full$obstruction_fixed, na.rm = TRUE), 0,
            "copd_fixed agrees with obstruction_fixed", hard = FALSE)
check_equal(sum(full$restriction_pct80_nhanes3 != full$low_fvc_pct80, na.rm = TRUE), 0,
            "restriction_pct80_nhanes3 agrees with low_fvc_pct80", hard = FALSE)
datasets <- list("250" = full, "150" = full %>% filter(qc_150ml))
for (k in names(datasets)) {
  saveRDS(datasets[[k]], file.path(local_dir, paste0("analysis_cohort_", k, ".rds")))
  data.table::fwrite(datasets[[k]], file.path(local_dir, paste0("analysis_cohort_", k, ".csv")))
  cat("  Saved analysis_cohort_", k, ": N = ", nrow(datasets[[k]]), ", ", ncol(datasets[[k]]), " columns\n", sep = "")
}
check_equal(identical(names(datasets[["250"]]), names(datasets[["150"]])), TRUE, "Same columns in both datasets")

# Only the analysis the editor requested (comment 4) is reported; the grade-based
# flags are kept for the grade table below
samples <- c(Main = "in_main", ATS_ERS_2019_150mL = "in_s2_ats2019_150")

# Which ndd grades each stricter definition keeps, by site
grade_by_def <- bind_rows(d, d %>% mutate(site = "Overall")) %>%
  group_by(site, quality_grade) %>%
  summarise(n = n(), kept_ATS2019_150mL = sum(in_s2_ats2019_150)) %>%
  ungroup()
write_out(grade_by_def, "05_qc_sensitivity", "grades_kept_by_definition_and_site.csv")

# ---- Sample sizes and exclusions by site -------------------------------------
sizes <- bind_rows(lapply(names(samples), function(s) {
  d %>% group_by(site) %>%
    summarise(retained = sum(.data[[samples[[s]]]]), main = n()) %>%
    bind_rows(summarise(., site = "Overall", retained = sum(retained), main = sum(main))) %>%
    mutate(sample = s, excluded = main - retained, pct_retained = round(100 * retained / main, 1))
})) %>% select(sample, site, main, retained, excluded, pct_retained)
print(sizes)
write_out(sizes, "05_qc_sensitivity", "sample_size_by_site.csv")

# ---- Who is excluded: characteristics of retained versus excluded ------------
describe <- function(x) {
  x %>% summarise(n = n(),
                  age_median = median(age), women_pct = round(100 * mean(sex == "0"), 1),
                  height_median = round(median(height), 3),
                  ever_smoking_pct = round(100 * mean(tobacco_use == "1", na.rm = TRUE), 1),
                  airflow_obstruction_pct = round(100 * mean(airflow_obstruction, na.rm = TRUE), 1),
                  lung_restriction_pct = round(100 * mean(lung_restriction, na.rm = TRUE), 1))
}
excl <- bind_rows(lapply(names(samples)[-1], function(s) {
  bind_rows(
    describe(d %>% filter(.data[[samples[[s]]]])) %>% mutate(group = "Retained"),
    describe(d %>% filter(!.data[[samples[[s]]]])) %>% mutate(group = "Excluded")
  ) %>% mutate(sample = s)
})) %>% select(sample, group, everything())
write_out(excl, "05_qc_sensitivity", "retained_vs_excluded_characteristics.csv")

# ---- Prevalence of airflow obstruction and restrictive spirometric pattern (GLI-Global) in each sample --------------------
prev <- bind_rows(lapply(names(samples), function(s) {
  prevalence_table(d %>% filter(.data[[samples[[s]]]]), primary_outcomes) %>%
    mutate(sample = s)
})) %>% select(sample, everything())
print(prev %>% filter(group == "Overall"))
write_out(prev, "05_qc_sensitivity", "prevalence_by_sample_and_site.csv")

# ---- Main associations in each sample ----------------------------------------
models <- bind_rows(lapply(names(samples), function(s) {
  fit_all_outcomes(d %>% filter(.data[[samples[[s]]]])) %>% mutate(sample = s)
})) %>% select(sample, everything())
write_out(models, "05_qc_sensitivity", "models_by_sample.csv")

# Side-by-side estimates for the response letter
wide <- models %>%
  select(sample, outcome, model, term, estimate_ci, n_model) %>%
  mutate(cell = paste0(estimate_ci, " [n=", n_model, "]")) %>%
  select(-estimate_ci, -n_model) %>%
  tidyr::pivot_wider(names_from = sample, values_from = cell)
write_out(wide, "05_qc_sensitivity", "models_side_by_side.csv")
cat(">>> 05 done\n")
