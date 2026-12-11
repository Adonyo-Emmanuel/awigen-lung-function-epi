# =============================================================================
# 04_spirometry_qc_audit.R
# Audits manoeuvre-level quality control for the analytical sample.
#   (a) Reconciles the field protocol (session ends at "Session complete" or
#       eight blows, SOP 402) with the analysis rule (>= 2 blows, >= 1 acceptable,
#       best acceptable value within 250 mL of any other blow).
#   (b) Derives the ndd quality grades empirically (number of acceptable blows and
#       spread of the two largest acceptable values), so that grades A to D2,
#       including C2, can be defined in the Methods.
#   (c) Counts operator overrides of the software acceptability flag and grade.
#
# Reviewer comments: R2-04 (three valid blows versus two manoeuvres), AE-04 (grades)
# ndd Easy on-PC operator's manual grades (FVC/FVL):
#   A  >= 3 acceptable, best two FEV1 and FVC within 100 mL
#   B  >= 3 acceptable, best two within 150 mL
#   C  >= 2 acceptable, best two within 200 mL
#   D1 >= 2 acceptable but not reproducible to C
#   D2 only one acceptable trial
#   F  no acceptable trial
#   C2 is not defined in the manual supplied; this script describes it from the data.
#
# Inputs : 00_local_data/analysis_cohort.rds, awigen_spirometry_pre_blows_with_REDCap_data.tsv
# Outputs: 04_qc_audit/*.csv, 00_local_data/qc_metrics.rds
# =============================================================================

source("R/00_config.R")
cat("\n>>> 04 SPIROMETRY QC AUDIT\n")

cohort <- readRDS(file.path(local_dir, "analysis_cohort.rds"))

# Blow selection and QC metrics: shared function in 00_config.R (also used by script 01)
qcm <- spirometry_qc_metrics()
pre_sel <- qcm$pre_sel
qc <- qcm$qc

a <- cohort %>% select(study_id, site, fev1, fvc, quality_grade) %>%
  left_join(qc, by = "study_id")
cat("  Cohort participants without manoeuvre-level data:", sum(is.na(a$n_blows)), "\n")

# ---- Reproduction of published best values and inclusion rule ----------------
repro <- data.frame(
  check = c("Manoeuvre-level data found",
            "Best acceptable FEV1 equals published FEV1 (within 1 mL)",
            "Best acceptable FVC equals published FVC (within 1 mL)",
            "Meets published 250 mL rule for FEV1 and FVC"),
  n = c(sum(!is.na(a$n_blows)),
        sum(abs(a$fev1_best_acc - a$fev1) <= 0.001, na.rm = TRUE),
        sum(abs(a$fvc_best_acc - a$fvc) <= 0.001, na.rm = TRUE),
        sum(a$main_rule_fev1 & a$main_rule_fvc, na.rm = TRUE)),
  of = nrow(a))
print(repro)
write_out(repro, "04_qc_audit", "reproduction_checks.csv")

# ---- (a) Blows and acceptable blows: protocol versus analysis rule -----------
blows <- a %>%
  mutate(acceptable_blows = cut(n_acceptable, c(-Inf, 0, 1, 2, Inf), labels = c("0", "1", "2", "3 or more")),
         total_blows = cut(n_blows, c(-Inf, 2, 3, 5, 8), labels = c("2", "3", "4-5", "6-8")))
write_out(bind_rows(category_by_site(blows, "acceptable_blows"), category_by_site(blows, "total_blows")),
          "04_qc_audit", "blows_and_acceptable_blows_by_site.csv")

# ---- (b) Empirical definition of each ndd grade ------------------------------
grade_def <- a %>%
  mutate(grade = ifelse(is.na(grade_ndd), quality_grade, grade_ndd)) %>%
  group_by(grade) %>%
  summarise(n = n(),
            acceptable_min = min(n_acceptable, na.rm = TRUE),
            acceptable_median = median(n_acceptable, na.rm = TRUE),
            acceptable_max = max(n_acceptable, na.rm = TRUE),
            pct_3plus_acceptable = round(100 * mean(n_acceptable >= 3, na.rm = TRUE), 1),
            pct_top2_within_100ml = round(100 * mean(max_top2_diff <= 0.100 + eps, na.rm = TRUE), 1),
            pct_top2_within_150ml = round(100 * mean(max_top2_diff <= 0.150 + eps, na.rm = TRUE), 1),
            pct_top2_within_200ml = round(100 * mean(max_top2_diff <= 0.200 + eps, na.rm = TRUE), 1),
            median_top2_diff_ml = round(1000 * median(max_top2_diff, na.rm = TRUE)),
            max_top2_diff_ml = if (all(is.na(max_top2_diff))) NA_real_ else round(1000 * max(max_top2_diff, na.rm = TRUE))) %>%
  arrange(grade)
print(grade_def)
write_out(grade_def, "04_qc_audit", "ndd_grade_empirical_definitions.csv")
write_out(category_by_site(a %>% mutate(grade = quality_grade), "grade"), "04_qc_audit", "grade_by_site.csv")

# ---- (c) Operator overrides --------------------------------------------------
overrides <- a %>%
  group_by(site) %>%
  summarise(n = n(),
            participants_with_blow_override = sum(n_override_blows > 0, na.rm = TRUE),
            participants_with_grade_override = sum(!is.na(grade_ndd_system) & grade_ndd != grade_ndd_system),
            acceptable_blows_operator = sum(n_acceptable, na.rm = TRUE),
            acceptable_blows_software = sum(n_acceptable_system, na.rm = TRUE))
write_out(overrides, "04_qc_audit", "operator_overrides_by_site.csv")

# ---- Published rule versus ATS/ERS 2019 150 mL repeatability -----------------
rule_cmp <- a %>%
  mutate(meets_ats2019_150 = ifelse(ats2019_150, "Yes", "No"),
         only_one_acceptable = ifelse(n_acceptable == 1, "Yes", "No"))
write_out(bind_rows(category_by_site(rule_cmp, "meets_ats2019_150"),
                    category_by_site(rule_cmp, "only_one_acceptable")),
          "04_qc_audit", "published_rule_vs_ats2019_by_site.csv")

saveRDS(qc, file.path(local_dir, "qc_metrics.rds"))
cat(">>> 04 done\n")
