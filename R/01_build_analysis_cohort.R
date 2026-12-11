# =============================================================================
# 01_build_analysis_cohort.R
# Rebuilds the analytical sample (N = 1,619) from the existing outputs, checks it
# against the published counts, and recomputes NHANES III African American
# predicted values so that later scripts start from one verified dataset.
#
# Reviewer comments supported: all (common input for every later script)
# Corrects HIV status (AE-03), SES (within-site quintiles of the asset score) and
# the coding of every other predictor; every
# later script uses the corrected variables.
# Inputs : lung_function_data_cleaned.csv, lung_function_data.csv, spirometry_hiv_phase2.csv,
#          ses_data_phase2.csv, awigen2_main_data.csv,
#          awigen_spirometry_repeatable_fev1_repeatable_fvc_NHANES3_AMR.tsv
#          (selection-process output; optionally the GWAS output for comparison),
#          awigen_spirometry_pre_blows_with_REDCap_data.tsv (150 mL flag)
# Outputs: 01_cohort/cohort_by_site.csv, 01_cohort/reproduction_checks.csv,
#          01_cohort/hiv_status_by_site.csv, 01_cohort/hiv_n_by_site.csv,
#          01_cohort/qc_output_versions_comparison.csv,
#          01_cohort/predictor_coding_corrections.csv,
#          01_cohort/ses_reference_population_cutpoints_by_site.csv,
#          01_cohort/ses_excluded_participants_check.csv,
#          01_cohort/analytical_sample_after_coding_correction.csv
#          01_cohort/main_analysis_sample_by_site.csv,
#          00_local_data/analysis_cohort.rds (participant-level, local only; N = 1,619 with
#          the 150 mL flag qc_150ml and the primary outcomes)
# =============================================================================

source("R/00_config.R")
cat("\n>>> 01 BUILD ANALYSIS COHORT\n")

# ---- Analytical dataset used for the published models ----------------------
cohort <- read_any(files$cohort) %>%
  mutate(study_id = std_id(study_id),
         gene_site = as.character(gene_site)) %>%
  rename(fev1 = FEV1.best, fvc = FVC.best, fev1_fvc = FEV1.best.FVC.best, pef = PEF.best)

if (anyDuplicated(cohort$study_id)) stop("Duplicated study_id in the cohort file.")
cohort$site <- site_name(cohort$gene_site)

check_equal(nrow(cohort), expected$n_total, "Analytical sample size")
site_n <- table(factor(cohort$site, levels = names(expected$n_by_site)))
check_equal(as.integer(site_n), expected$n_by_site, "Analytical sample by site")

# Sex coding check: 1 = male, 0 = female (males should be taller on average)
sex_height <- tapply(as.numeric(cohort$height), as.character(cohort$sex), mean, na.rm = TRUE)
print(sex_height)
if (!all(c("0", "1") %in% names(sex_height)) || sex_height["1"] <= sex_height["0"]) {
  stop("Unexpected sex coding: expected 0 = female, 1 = male. Check demo_gender.")
}

# ---- Original QC output: quality grade and published outcome flags ----------
nh <- read_any(files$nhanes_main, sep = "\t") %>%
  mutate(study_id = std_id(patient_id)) %>%
  distinct(study_id, .keep_all = TRUE) %>%
  transmute(study_id,
            quality_grade = as.character(quality_grade),
            any_gold_original = as.integer(any_GOLD_NHANES3_AMR),
            restrict_original = as.integer(restrict_NHANES3_AMR))

cohort <- cohort %>% left_join(nh, by = "study_id")
cat("  Participants without a QC record:", sum(is.na(cohort$any_gold_original)), "\n")

# ---- Corrected HIV status (AE-03) ---------------------------------------------
hiv_raw <- read_any(files$hiv) %>%
  mutate(study_id = std_id(study_id)) %>%
  distinct(study_id, .keep_all = TRUE) %>%
  select(study_id, hiv_positive, result_hiv)
cohort <- cohort %>%
  rename(hiv_status_submitted = hiv_status) %>%
  left_join(hiv_raw, by = "study_id") %>%
  mutate(hiv_status = derive_hiv_status(hiv_positive, result_hiv),
         hiv_source = hiv_source(hiv_positive, result_hiv)) %>%
  rename(hiv_positive_raw = hiv_positive, result_hiv_raw = result_hiv)

hiv_tab <- bind_rows(
  cohort %>% count(site, hiv_source),
  cohort %>% count(hiv_source) %>% mutate(site = "Overall")
) %>% group_by(site) %>% mutate(pct = round(100 * n / sum(n), 1)) %>% ungroup()
print(hiv_tab %>% filter(site == "Overall"))
write_out(hiv_tab, "01_cohort", "hiv_status_by_site.csv")
hiv_n <- cohort %>% group_by(site) %>%
  summarise(n_total = n(), n_hiv_known = sum(!is.na(hiv_status)),
            n_positive = sum(hiv_status == 1, na.rm = TRUE), n_negative = sum(hiv_status == 0, na.rm = TRUE),
            recoded_from_negative_to_missing = sum(hiv_status_submitted %in% 0 & is.na(hiv_status))) %>%
  bind_rows(summarise(., site = "Overall", across(where(is.numeric), sum)))
print(hiv_n)
write_out(hiv_n, "01_cohort", "hiv_n_by_site.csv")

# ---- Recompute NHANES III (African American) values with rspiro --------------
add_nhanes <- function(cohort) {
g <- rspiro_gender(cohort$sex)
age <- as.numeric(cohort$age); ht <- as.numeric(cohort$height)
cohort %>%
  mutate(
    pred_fev1_nh  = pred_NHANES3(age, ht, g, 2, param = "FEV1"),
    pred_fvc_nh   = pred_NHANES3(age, ht, g, 2, param = "FVC"),
    lln_fvc_nh    = LLN_NHANES3(age, ht, g, 2, param = "FVC"),
    lln_ratio_nh  = LLN_NHANES3(age, ht, g, 2, param = "FEV1FVC"),
    pctpred_fev1_nh = 100 * fev1 / pred_fev1_nh,
    pctpred_fvc_nh  = 100 * fvc / pred_fvc_nh,
    obstruction_fixed = as.integer(fev1_fvc < 0.70),
    low_fvc_pct80 = as.integer(fev1_fvc >= 0.70 & pctpred_fvc_nh < 80),
    gold_stage = case_when(
      obstruction_fixed == 0 ~ "No obstruction",
      is.na(pctpred_fev1_nh) ~ NA_character_,
      pctpred_fev1_nh >= 80 ~ "GOLD 1",
      pctpred_fev1_nh >= 50 ~ "GOLD 2",
      pctpred_fev1_nh >= 30 ~ "GOLD 3",
      TRUE ~ "GOLD 4")
  )
}
cohort <- add_nhanes(cohort)

checks <- data.frame(
  check = c("Obstruction (FEV1/FVC < 0.70)", "Low FVC (FEV1/FVC >= 0.70, FVC < 80% predicted)",
            "Agreement with original obstruction flag", "Agreement with original low FVC flag"),
  observed = c(sum(cohort$obstruction_fixed, na.rm = TRUE), sum(cohort$low_fvc_pct80, na.rm = TRUE),
               sum(cohort$obstruction_fixed == cohort$any_gold_original, na.rm = TRUE),
               sum(cohort$low_fvc_pct80 == cohort$restrict_original, na.rm = TRUE)),
  expected = c(expected$n_obstruction, expected$n_low_fvc, expected$n_total, expected$n_total)
)
print(checks)
write_out(checks, "01_cohort", "reproduction_checks.csv")
check_equal(checks$observed[1], expected$n_obstruction, "Obstruction count")
# Soft check: height in the cohort file is rounded to 1 mm, so a few borderline
# participants can switch class; disagreements are listed in reproduction_checks.csv
check_equal(checks$observed[2], expected$n_low_fvc, "Low FVC count", hard = FALSE)

cat("  Participants without NHANES III predictions (rspiro returns NA above 95 years):",
    sum(is.na(cohort$pred_fvc_nh)), "\n")

# ---- Ages outside equation ranges (used in script 06) ------------------------
by_site <- cohort %>%
  group_by(site) %>%
  summarise(n = n(), women = sum(sex == "0"), age_min = min(age), age_max = max(age),
            age_over_80 = sum(age > 80), age_over_95 = sum(age > 95)) %>%
  bind_rows(cohort %>% summarise(site = "Overall", n = n(), women = sum(sex == "0"),
                                 age_min = min(age), age_max = max(age),
                                 age_over_80 = sum(age > 80), age_over_95 = sum(age > 95)))
print(by_site)
write_out(by_site, "01_cohort", "cohort_by_site.csv")

# ---- Optional: compare the selection-process QC output with the GWAS run -------
gwas_file <- files$nhanes_main_gwas
if (file.exists(gwas_file)) {
  read_qc <- function(f) read_any(f, sep = "\t") %>%
    mutate(study_id = std_id(patient_id)) %>% distinct(study_id, .keep_all = TRUE) %>%
    transmute(study_id, fev1 = FEV1_best_repeatable_value, fvc = FVC_best_repeatable_value,
              grade = as.character(quality_grade), obstruction = as.integer(any_GOLD_NHANES3_AMR))
  a <- read_qc(files$nhanes_main); b <- read_qc(gwas_file)
  ab <- inner_join(a, b, by = "study_id", suffix = c("_selection", "_gwas"))
  in_cohort <- ab$study_id %in% cohort$study_id
  cmp <- data.frame(
    check = c("Participants in selection-process output", "Participants in GWAS output",
              "In both", "Only in selection-process output", "Only in GWAS output",
              "Analytical sample (1,619) found in GWAS output",
              "FEV1 differs by > 1 mL (analytical sample)", "FVC differs by > 1 mL (analytical sample)",
              "Quality grade differs (analytical sample)", "Obstruction flag differs (analytical sample)"),
    n = c(nrow(a), nrow(b), nrow(ab), sum(!a$study_id %in% b$study_id), sum(!b$study_id %in% a$study_id),
          sum(cohort$study_id %in% b$study_id),
          sum(abs(ab$fev1_selection - ab$fev1_gwas)[in_cohort] > 0.001, na.rm = TRUE),
          sum(abs(ab$fvc_selection - ab$fvc_gwas)[in_cohort] > 0.001, na.rm = TRUE),
          sum((ab$grade_selection != ab$grade_gwas)[in_cohort], na.rm = TRUE),
          sum((ab$obstruction_selection != ab$obstruction_gwas)[in_cohort], na.rm = TRUE)))
  print(cmp)
  write_out(cmp, "01_cohort", "qc_output_versions_comparison.csv")
} else {
  cat("  GWAS QC output not in input_dir/gwas_run; version comparison skipped\n")
}

# ---- Corrected SES: within-site quintiles of the raw asset score ---------------
ses_raw <- read_any(files$ses) %>% mutate(study_id = std_id(study_id))
if (anyDuplicated(ses_raw$study_id)) stop("Duplicated study_id in ses_data_phase2.csv")
w2 <- read_any(files$wave2_main) %>% mutate(study_id = std_id(study_id)) %>%
  distinct(study_id, .keep_all = TRUE)
if (!"gene_site" %in% names(w2)) stop("awigen2_main_data.csv has no gene_site column")
w2_keep <- intersect(c("study_id", "gene_site", "SES_quintile", "hous_ses_quintiles"), names(w2))
ses_ref <- ses_raw %>%
  left_join(w2[, w2_keep] %>% rename(any_of(c(ses_pooled_ntile = "SES_quintile",
                                               ses_hous_quintile = "hous_ses_quintiles"))),
            by = "study_id") %>%
  mutate(gene_site = as.character(gene_site),
         ses_c = suppressWarnings(as.numeric(ses_c)),
         ses_c = ifelse(ses_c %in% c(-999, -8, -555), NA, ses_c),
         ses_site_quintile = site_quintile(ses_c, gene_site))
cat("  SES reference population:", nrow(ses_raw), "participants;",
    sum(is.na(ses_ref$gene_site)), "without a site;", sum(is.na(ses_ref$ses_c)), "without a score\n")
if (any(ses_ref$ses_c < 0 | ses_ref$ses_c != round(ses_ref$ses_c), na.rm = TRUE))
  stop("ses_c contains negative or non-integer values; check the codebook before continuing")

ses_cuts <- ses_ref %>% filter(!is.na(gene_site), !is.na(ses_c)) %>% group_by(gene_site) %>%
  summarise(n_reference = n(), score_min = min(ses_c), score_median = median(ses_c), score_max = max(ses_c),
            cut_p20 = quantile(ses_c, 0.2), cut_p40 = quantile(ses_c, 0.4),
            cut_p60 = quantile(ses_c, 0.6), cut_p80 = quantile(ses_c, 0.8)) %>%
  mutate(site = site_name(gene_site))
ses_ref_dist <- ses_ref %>% filter(!is.na(ses_site_quintile)) %>%
  count(gene_site, ses_site_quintile) %>% group_by(gene_site) %>%
  mutate(pct = round(100 * n / sum(n), 1)) %>% ungroup() %>%
  tidyr::pivot_wider(names_from = ses_site_quintile, values_from = c(n, pct), names_prefix = "Q")
ses_ref_tab <- ses_cuts %>% left_join(ses_ref_dist, by = "gene_site") %>% select(site, everything(), -gene_site)
print(ses_ref_tab)
write_out(ses_ref_tab, "01_cohort", "ses_reference_population_cutpoints_by_site.csv")

cohort <- cohort %>%
  left_join(ses_ref %>% select(study_id, ses_score = ses_c, ses_site_quintile, any_of(c("ses_pooled_ntile", "ses_hous_quintile"))),
            by = "study_id")
cat("  Analytical sample without an SES score:", sum(is.na(cohort$ses_site_quintile)), "\n")
site_mismatch <- sum(cohort$study_id %in% w2$study_id &
                       as.character(w2$gene_site[match(cohort$study_id, w2$study_id)]) != cohort$gene_site, na.rm = TRUE)
check_equal(site_mismatch, 0, "Site agreement between cohort and awigen2_main_data.csv")

# Participants excluded from the submitted sample: would the corrected SES change N?
raw_all <- read_any(files$cohort_raw) %>% mutate(study_id = std_id(study_id)) %>%
  distinct(study_id, .keep_all = TRUE) %>%
  filter(as.character(gene_site) %in% analysis_sites, !study_id %in% cohort$study_id)
other_cov <- setdiff(base_covariates, "ses_quintile")
raw_clean <- as.data.frame(lapply(setNames(other_cov, other_cov), function(v) clean_value(raw_all[[v]], v)))
new_ses <- ses_ref$ses_site_quintile[match(raw_all$study_id, ses_ref$study_id)]
excluded_tab <- data.frame(site = site_name(raw_all$gene_site),
                           other_covariates_complete = complete.cases(raw_clean),
                           submitted_ses_missing = is.na(clean_value(raw_all$ses_quintile, "ses_quintile")),
                           corrected_ses_available = !is.na(new_ses)) %>%
  group_by(site) %>%
  summarise(n_not_in_submitted_sample = n(),
            other_covariates_complete = sum(other_covariates_complete),
            excluded_only_for_submitted_ses = sum(other_covariates_complete & submitted_ses_missing),
            of_these_with_corrected_ses = sum(other_covariates_complete & submitted_ses_missing & corrected_ses_available)) %>%
  bind_rows(summarise(., site = "Overall", across(where(is.numeric), sum)))
print(excluded_tab)
write_out(excluded_tab, "01_cohort", "ses_excluded_participants_check.csv")

# ---- Corrected predictor coding ------------------------------------------------
raw <- read_any(files$cohort_raw) %>%
  mutate(study_id = std_id(study_id)) %>%
  distinct(study_id, .keep_all = TRUE) %>%
  select(study_id, all_of(names(valid_rules)))
miss_raw <- setdiff(cohort$study_id, raw$study_id)
if (length(miss_raw)) stop(length(miss_raw), " cohort participants are missing from lung_function_data.csv")

changes <- list()
for (v in names(valid_rules)) {
  submitted <- cohort[[v]]
  raw_v <- raw[[v]][match(cohort$study_id, raw$study_id)]
  corrected <- clean_value(raw_v, v)
  if (v == "ses_quintile") corrected <- cohort$ses_site_quintile   # corrected SES (see 00_config.R)
  cohort[[paste0(v, "_raw")]] <- raw_v
  cohort[[paste0(v, "_submitted")]] <- submitted
  cohort[[v]] <- corrected
  same <- (is.na(submitted) & is.na(corrected)) |
    (!is.na(submitted) & !is.na(corrected) & as.character(submitted) == as.character(corrected))
  changes[[v]] <- data.frame(
    variable = v,
    n_nonmissing_submitted = sum(!is.na(submitted)),
    n_nonmissing_corrected = sum(!is.na(corrected)),
    n_set_to_missing = sum(!is.na(submitted) & is.na(corrected)),
    n_value_changed = sum(!same & !is.na(corrected)),
    invalid_values_submitted = paste(sort(unique(as.character(submitted[!is.na(submitted) & is.na(corrected)]))), collapse = " | "))
}
changes <- bind_rows(changes)
print(changes)
write_out(changes, "01_cohort", "predictor_coding_corrections.csv")

# Analytical sample after correction: complete base covariates, as in the submission
cohort <- add_nhanes(cohort)
complete_base <- complete.cases(cohort[, base_covariates])
after <- cohort %>% mutate(kept = complete_base) %>% group_by(site) %>%
  summarise(n_submitted = n(), n_after_correction = sum(kept),
            obstruction_after = sum(obstruction_fixed[kept], na.rm = TRUE),
            low_fvc_after = sum(low_fvc_pct80[kept], na.rm = TRUE)) %>%
  bind_rows(summarise(., site = "Overall", across(where(is.numeric), sum)))
print(after)
write_out(after, "01_cohort", "analytical_sample_after_coding_correction.csv")
saveRDS(cohort, file.path(local_dir, "submitted_sample_1619.rds"))   # used by script 02 (predictor audit)
cohort <- cohort[complete_base, ]

# ---- Primary analysis variables (see MAIN ANALYSIS in 00_config.R) ----------
# ATS/ERS 2019 150 mL repeatability flag from the manoeuvre-level data, and airflow
# obstruction and restrictive spirometric pattern under GLI-Global
qc150 <- spirometry_qc_metrics()$qc %>% select(study_id, qc_150ml = ats2019_150)
cohort <- cohort %>% left_join(qc150, by = "study_id") %>% mutate(qc_150ml = qc_150ml %in% TRUE)
cohort <- add_primary_outcomes(add_reference_equations(cohort))
primary_n <- cohort %>% group_by(site) %>%
  summarise(n_250ml = n(), n_150ml = sum(qc_150ml),
            airflow_obstruction_150ml = sum(airflow_obstruction[qc_150ml] == 1, na.rm = TRUE),
            lung_restriction_150ml = sum(lung_restriction[qc_150ml] == 1, na.rm = TRUE)) %>%
  bind_rows(summarise(., site = "Overall", across(where(is.numeric), sum)))
print(primary_n)
write_out(primary_n, "01_cohort", "main_analysis_sample_by_site.csv")

saveRDS(cohort, file.path(local_dir, "analysis_cohort.rds"))
cat(">>> 01 done\n")
