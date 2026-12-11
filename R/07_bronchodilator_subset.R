# =============================================================================
# 07_bronchodilator_subset.R
# Describes bronchodilator responsiveness testing in the main analytical sample (ATS/ERS
# 150 mL criterion) and in the sensitivity sample (250 mL criterion).
# SOP 403: participants with FEV1/FVC < 0.70 receive 400 ug salbutamol via a
# spacer and repeat spirometry after 15 minutes.
#   (a) Who was retested, by site, among participants with pre-bronchodilator
#       FEV1/FVC < 0.70, and whether retested and non-retested participants differ
#   (b) Interval between salbutamol administration and the first post-test blow
#   (c) Paired pre- and post-bronchodilator values in the retested subset only
#       (no extrapolation to the whole sample)
#
# Reviewer comments: R2-03 (selection for retesting), R2-05 (pre versus post),
#   AE-01 (pre-bronchodilator airflow obstruction is not confirmed COPD)
# Inputs : 00_local_data/analysis_cohort.rds, awigen_spirometry_post_blows_with_REDCap_data.tsv
# Outputs: 07_bronchodilator/*.csv
# =============================================================================

source("R/00_config.R")
cat("\n>>> 07 BRONCHODILATOR SUBSET\n")

cohort <- readRDS(file.path(local_dir, "analysis_cohort.rds"))

post <- read_any(files$post_trials, sep = "\t") %>%
  mutate(study_id = std_id(patient_id),
         accepted = as_flag(trial_accepted),
         test_day = as.Date(substr(as.character(test_date), 1, 10)),
         test_dt = as.POSIXct(as.character(test_date), format = "%Y-%m-%d %H:%M:%S"),
         .row = row_number()) %>%
  filter(study_id %in% cohort$study_id) %>%   # selection-process notebook: no FEV1 < FVC filter
  group_by(study_id) %>%
  filter(test_day == min(test_day, na.rm = TRUE)) %>%
  arrange(test_dt, .row, .by_group = TRUE) %>%
  filter(row_number() <= 8) %>%
  ungroup()

to_minutes <- function(x) {
  # Times stored as seconds after midnight (e.g. 41091 = 11:24:51, as test_time is read
  # from the post-bronchodilator file) are converted directly
  if (is.numeric(x) || inherits(x, "ITime")) return(ifelse(as.numeric(x) >= 0, as.numeric(x) / 60, NA_real_))
  num <- suppressWarnings(as.numeric(x))
  secs <- !grepl(":", x) & !is.na(num) & num >= 0 & num < 86400
  x <- trimws(as.character(x))
  x <- sub("^.* ", "", x)                     # drop a date part if present
  p <- strsplit(x, ":", fixed = TRUE)
  vapply(p, function(v) {
    v <- suppressWarnings(as.numeric(v))
    if (length(v) < 2 || any(is.na(v[1:2]))) NA_real_ else v[1] * 60 + v[2] + ifelse(length(v) >= 3, v[3] / 60, 0)
  }, numeric(1)) %>% { ifelse(secs, num / 60, .) }
}

main_rule <- function(x, acc) {
  if (!any(acc %in% TRUE)) return(FALSE)
  best <- max(round(x, qc_round_digits)[acc %in% TRUE], na.rm = TRUE)
  best_row <- which(acc %in% TRUE & round(x, qc_round_digits) == best)[1]
  any(abs(round(x, qc_round_digits)[-best_row] - best) <= 0.250 + eps, na.rm = TRUE)
}

# Columns that could hold the salbutamol administration time (printed for checking)
rc_names <- if (file.exists(files$redcap_spiro)) names(read_any(files$redcap_spiro, nrows = 1)) else character(0)
cat("  Time-related columns in the post-bronchodilator file:",
    paste(grep("time|date|salb|bronch|bd", names(post), ignore.case = TRUE, value = TRUE), collapse = ", "), "\n")
cat("  Time-related columns in the REDCap spirometry file:",
    paste(grep("time|salb|bronch|bd", rc_names, ignore.case = TRUE, value = TRUE), collapse = ", "), "\n")
time_col <- intersect(c("test_time", "test_date"), names(post))[1]
# Salbutamol administration (yes/no and time) is recorded in the REDCap spirometry form
rc_salb <- if (file.exists(files$redcap_spiro)) {
  rc0 <- read_any(files$redcap_spiro) %>% mutate(study_id = std_id(study_id))
  cat("  REDCap spirometry rows:", nrow(rc0), "for", n_distinct(rc0$study_id), "participants\n")
  # A participant can have more than one REDCap row; keep the first valid value of each item
  # (codes such as -555 and blanks are not valid times)
  first_valid <- function(x, ok) { x <- x[ok]; if (length(x)) x[1] else NA }
  rc0 %>% group_by(study_id) %>%
    summarise(
      rspir_salb_admin = if ("rspir_salb_admin" %in% names(rc0))
        first_valid(suppressWarnings(as.numeric(rspir_salb_admin)),
                    suppressWarnings(as.numeric(rspir_salb_admin)) %in% c(0, 1)) else NA,
      rspir_salb_time_admin = if ("rspir_salb_time_admin" %in% names(rc0))
        first_valid(as.character(rspir_salb_time_admin), !is.na(to_minutes(rspir_salb_time_admin))) else NA,
      .groups = "drop")
} else data.frame(study_id = character(0))
cat("  Salbutamol time found in REDCap for",
    sum(!is.na(to_minutes(rc_salb$rspir_salb_time_admin[rc_salb$study_id %in% post$study_id]))),
    "retested participants\n")

cat("  Example post-bronchodilator test times:", paste(head(unique(as.character(post[[time_col]])), 3), collapse = ", "), "\n")
post_pp <- post %>%
  group_by(study_id) %>%
  summarise(
    post_blows = n(),
    post_acceptable = sum(accepted %in% TRUE),
    post_fev1 = suppressWarnings(max(fev1[accepted %in% TRUE])),
    post_fvc = suppressWarnings(max(fvc[accepted %in% TRUE])),
    post_meets_250_rule = main_rule(fev1, accepted) & main_rule(fvc, accepted),
    # ATS/ERS 2019 150 mL criterion, same function and tolerance as the pre-bronchodilator check
    # in spirometry_qc_metrics(): two largest acceptable FEV1 and FVC each within 150 mL
    post_meets_150_rule = sum(accepted %in% TRUE) >= 2 &
      isTRUE(top2_diff(fev1[accepted %in% TRUE]) <= tol_150 + eps) &
      isTRUE(top2_diff(fvc[accepted %in% TRUE]) <= tol_150 + eps),
    first_blow_min = if (!is.na(time_col)) suppressWarnings(min(to_minutes(.data[[time_col]]), na.rm = TRUE)) else NA_real_
  ) %>%
  left_join(rc_salb %>% transmute(study_id, salb_min = if ("rspir_salb_time_admin" %in% names(rc_salb))
                                    to_minutes(rspir_salb_time_admin) else NA_real_),
            by = "study_id") %>%
  mutate(across(c(post_fev1, post_fvc, first_blow_min), ~ ifelse(is.finite(.x), .x, NA_real_)),
         post_ratio = post_fev1 / post_fvc,
         minutes_after_salbutamol = first_blow_min - salb_min)

d_all <- cohort %>% left_join(post_pp, by = "study_id") %>%
  mutate(retested = !is.na(post_blows))

# Each output is produced for the main analytical sample (ATS/ERS 150 mL criterion) and for
# the sensitivity sample (250 mL criterion), stacked with a 'sample' column. Percentage
# predicted values and GOLD stages use GLI-Global, as in the main analysis.
samples <- list("150 mL (main)" = d_all %>% filter(qc_150ml), "250 mL (sensitivity)" = d_all)
out <- list()
add <- function(name, df, smp) out[[name]] <<- bind_rows(out[[name]], df %>% mutate(sample = smp, .before = 1))

for (smp in names(samples)) {
  d <- samples[[smp]]
  rep_col <- if (smp == "150 mL (main)") "post_meets_150_rule" else "post_meets_250_rule"
  d$post_repeatable <- d[[rep_col]] %in% TRUE
  cat("\n  Sample:", smp, "N =", nrow(d), "\n")

  # Salbutamol recorded as given (REDCap) against post-bronchodilator blows found, by site
  if ("rspir_salb_admin" %in% names(rc_salb)) {
    salb_tab <- d %>% left_join(rc_salb %>% select(study_id, rspir_salb_admin), by = "study_id") %>%
      mutate(salbutamol_recorded = case_when(rspir_salb_admin %in% 1 ~ "Yes", rspir_salb_admin %in% 0 ~ "No",
                                             TRUE ~ "Not recorded"),
             pre_obstruction = ifelse(obstruction_fixed == 1, "FEV1/FVC < 0.70", "FEV1/FVC >= 0.70")) %>%
      count(site, pre_obstruction, salbutamol_recorded, retested)
    add("salbutamol_recorded_vs_retested_by_site.csv", salb_tab, smp)
  }

  # ---- (a) Retesting by site and pre-bronchodilator obstruction --------------
  dd <- d %>% mutate(pre_obstruction = ifelse(obstruction_fixed == 1, "FEV1/FVC < 0.70", "FEV1/FVC >= 0.70"))
  retest <- dd %>% group_by(pre_obstruction, site) %>%
    summarise(n = n(), n_retested = sum(retested), pct_retested = round(100 * mean(retested), 1), .groups = "drop") %>%
    bind_rows(dd %>% group_by(pre_obstruction) %>%
                summarise(site = "Overall", n = n(), n_retested = sum(retested),
                          pct_retested = round(100 * mean(retested), 1)))
  print(retest)
  add("retesting_by_site.csv", retest, smp)

  ob <- d %>% filter(obstruction_fixed == 1)
  cmp <- ob %>%
    mutate(group = ifelse(retested, "Retested", "Not retested")) %>%
    group_by(group) %>%
    summarise(n = n(), age_median = median(age), women_pct = round(100 * mean(sex == "0"), 1),
              ever_smoking_pct = round(100 * mean(tobacco_use == "1", na.rm = TRUE), 1),
              pre_ratio_median = round(median(fev1_fvc), 3),
              pre_fev1_pctpred_median = round(median(pctpred_fev1_gliglobal), 1),
              gold2plus_pct = round(100 * mean(gold_gliglobal %in% c("GOLD 2", "GOLD 3", "GOLD 4")), 1))
  add("retested_vs_not_retested.csv", cmp, smp)
  add("retested_among_obstructed_by_site.csv",
      category_by_site(ob %>% mutate(retested = ifelse(retested, "Yes", "No")), "retested"), smp)

  # ---- (b) Interval after salbutamol -----------------------------------------
  rt <- ob %>% filter(retested)
  timing <- rt %>%
    summarise(n_retested = n(), n_with_times = sum(!is.na(minutes_after_salbutamol)),
              min = min(minutes_after_salbutamol, na.rm = TRUE),
              q1 = quantile(minutes_after_salbutamol, 0.25, na.rm = TRUE),
              median = median(minutes_after_salbutamol, na.rm = TRUE),
              q3 = quantile(minutes_after_salbutamol, 0.75, na.rm = TRUE),
              max = max(minutes_after_salbutamol, na.rm = TRUE),
              n_10_to_20_min = sum(minutes_after_salbutamol >= 10 & minutes_after_salbutamol <= 20, na.rm = TRUE),
              n_under_10_min = sum(minutes_after_salbutamol < 10, na.rm = TRUE),
              n_over_20_min = sum(minutes_after_salbutamol > 20, na.rm = TRUE)) %>%
    mutate(across(where(is.numeric), ~ round(.x, 1)))
  add("minutes_after_salbutamol.csv", timing, smp)

  # ---- (c) Paired pre and post values in the retested subset -----------------
  paired <- rt %>% filter(!is.na(post_ratio)) %>%
    mutate(fev1_change_ml = 1000 * (post_fev1 - fev1),
           fvc_change_ml = 1000 * (post_fvc - fvc),
           fev1_change_pct_pred = 100 * (post_fev1 - fev1) / pred_fev1_gliglobal,
           fvc_change_pct_pred = 100 * (post_fvc - fvc) / pred_fvc_gliglobal,
           persistent = post_ratio < 0.70,
           responsive_ers_ats_2022 = fev1_change_pct_pred > 10 | fvc_change_pct_pred > 10)
  summ <- function(x) if (length(x)) sprintf("%.0f (%.0f, %.0f)", median(x), quantile(x, 0.25), quantile(x, 0.75)) else NA_character_
  psum <- function(x, label) x %>% summarise(subset = label, n = n(),
                       persistent_obstruction = sum(persistent),
                       responsive_ers_ats_2022 = sum(responsive_ers_ats_2022),
                       fev1_change_ml_median_iqr = summ(fev1_change_ml),
                       fvc_change_ml_median_iqr = summ(fvc_change_ml))
  paired_tab <- bind_rows(psum(paired, "Retested with >= 1 acceptable post blow"),
                          psum(paired %>% filter(post_repeatable),
                               ifelse(smp == "150 mL (main)", "Retested and post blows meet the 150 mL criterion",
                                      "Retested and post blows meet the 250 mL criterion")))
  print(paired_tab)
  add("paired_pre_post_summary.csv", paired_tab, smp)
  add("persistent_obstruction_by_site.csv", paired %>% count(site, persistent), smp)

  # ---- (d) Main definition (FEV1/FVC < GLI-Global LLN) alongside the protocol threshold ----
  # The SOP offered retesting at FEV1/FVC < 0.70 (decided in the field, LLN not available).
  # Here: participants with airflow obstruction (FEV1/FVC < LLN), how many met the protocol
  # threshold, how many were retested, and persistence after bronchodilator by the LLN
  # (post FEV1/FVC < pre-test GLI-Global LLN; same person, same LLN) and by the fixed ratio.
  lln <- d %>% filter(airflow_obstruction == 1)
  lln_post <- lln %>% filter(retested, !is.na(post_ratio))
  lln_rep  <- lln_post %>% filter(post_repeatable)
  fixed_post <- paired   # retested under the protocol threshold, acceptable post blow
  fixed_rep  <- paired %>% filter(post_repeatable)
  lln_tab <- data.frame(
    n_airflow_obstruction_lln            = nrow(lln),
    n_lln_and_ratio_below_070            = sum(lln$fev1_fvc < 0.70),
    n_lln_but_ratio_070_or_above         = sum(lln$fev1_fvc >= 0.70),
    n_lln_retested                       = sum(lln$retested),
    n_lln_with_acceptable_post           = nrow(lln_post),
    n_lln_persistent_post_below_lln      = sum(lln_post$post_ratio < lln_post$lln_ratio_gliglobal),
    n_lln_persistent_post_below_070      = sum(lln_post$post_ratio < 0.70),
    n_protocol_retested_with_post        = nrow(fixed_post),
    n_protocol_persistent_post_below_lln = sum(fixed_post$post_ratio < fixed_post$lln_ratio_gliglobal),
    n_protocol_persistent_post_below_070 = sum(fixed_post$persistent),
    repeatability_criterion_post         = ifelse(smp == "150 mL (main)", "150 mL", "250 mL"),
    n_lln_repeatable_post                = nrow(lln_rep),
    n_lln_repeatable_persistent_below_lln = sum(lln_rep$post_ratio < lln_rep$lln_ratio_gliglobal),
    n_protocol_repeatable_post           = nrow(fixed_rep),
    n_protocol_repeatable_persistent_below_070 = sum(fixed_rep$persistent))
  print(lln_tab)
  add("lln_retesting_and_persistence.csv", lln_tab, smp)
}

for (nm in names(out)) write_out(out[[nm]], "07_bronchodilator", nm)
cat(">>> 07 done\n")
