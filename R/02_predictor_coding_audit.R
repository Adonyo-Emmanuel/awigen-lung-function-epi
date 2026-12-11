# =============================================================================
# 02_predictor_coding_audit.R
# Tabulates the raw codes of every regression predictor in the submitted
# analytical sample (N = 1,619), overall and by site, with codebook labels, and
# shows how each code was handled in the submission and after correction.
#
# Reviewer comments: AE-03 (coding of HIV and, by extension, every predictor),
#   and the request for tabulated summaries of the predictors including
#   Yes, No, Don't know, Declined, No information, Not applicable and Missing
# Inputs : 00_local_data/submitted_sample_1619.rds (written by script 01)
# Outputs: 02_predictor_audit/*.csv, including the SES comparison tables
# =============================================================================

source("R/00_config.R")
cat("\n>>> 02 PREDICTOR CODING AUDIT\n")

d <- readRDS(file.path(local_dir, "submitted_sample_1619.rds"))

label_code <- function(x, binary = TRUE) {
  v <- ifelse(is.na(x), "Missing", as.character(x))
  if (!binary) return(v)
  lab <- ifelse(v %in% names(code_labels), code_labels[v], NA)
  ifelse(v == "Missing", "Missing", ifelse(is.na(lab), v, paste0(lab, " (", v, ")")))
}

# ---- Categorical predictors: raw code, submitted handling, corrected handling --
cat_vars <- c("sex", binary_predictors, "solid_fuel_exposure", "ses_quintile")
raw_tab <- bind_rows(lapply(cat_vars, function(v) {
  x <- d %>% transmute(site,
                       raw_code = label_code(.data[[paste0(v, "_raw")]], binary = v %in% binary_predictors),
                       submitted = ifelse(is.na(.data[[paste0(v, "_submitted")]]), "Missing", as.character(.data[[paste0(v, "_submitted")]])),
                       corrected = ifelse(is.na(.data[[v]]), "Missing", as.character(.data[[v]])))
  bind_rows(x, x %>% mutate(site = "Overall")) %>%
    count(site, raw_code, submitted, corrected, name = "n") %>%
    group_by(site) %>% mutate(pct = round(100 * n / sum(n), 1)) %>% ungroup() %>%
    mutate(variable = v)
})) %>% select(variable, site, raw_code, submitted, corrected, n, pct)
write_out(raw_tab, "02_predictor_audit", "categorical_predictor_codes_by_site.csv")

# Reviewer table: raw response categories by site (wide)
reviewer_tab <- raw_tab %>%
  group_by(variable, site, raw_code) %>% summarise(n = sum(n)) %>%
  group_by(variable, site) %>% mutate(cell = sprintf("%d (%.1f%%)", n, 100 * n / sum(n))) %>%
  ungroup() %>% select(-n) %>%
  tidyr::pivot_wider(names_from = site, values_from = cell, values_fill = "0 (0.0%)") %>%
  select(variable, raw_code, Overall, everything()) %>%
  arrange(variable, raw_code)
write_out(reviewer_tab, "02_predictor_audit", "predictor_response_categories_reviewer_table.csv")

# ---- HIV source items ----------------------------------------------------------
hiv_tab <- bind_rows(lapply(c("hiv_positive_raw", "result_hiv_raw"), function(v) {
  x <- d %>% transmute(site, raw_code = label_code(.data[[v]]),
                       corrected = ifelse(is.na(hiv_status), "Missing", as.character(hiv_status)))
  bind_rows(x, x %>% mutate(site = "Overall")) %>% count(site, raw_code, corrected) %>%
    group_by(site) %>% mutate(pct = round(100 * n / sum(n), 1)) %>% ungroup() %>%
    mutate(variable = sub("_raw$", "", v))
})) %>% select(variable, site, raw_code, corrected, n, pct)
write_out(hiv_tab, "02_predictor_audit", "hiv_item_codes_by_site.csv")

# HIV ascertainment by site (editor comment 3): positive, negative, untested, declined, missing
hiv_cat_levels <- c("Positive, self-reported known status", "Positive, voluntary test at wave 2",
                    "Negative, voluntary test at wave 2")
hiv_asc <- d %>%
  mutate(sr = suppressWarnings(as.numeric(hiv_positive_raw)), tr = suppressWarnings(as.numeric(result_hiv_raw)),
         category = case_when(sr %in% 1 ~ hiv_cat_levels[1], tr %in% 1 ~ hiv_cat_levels[2],
                              tr %in% 0 ~ hiv_cat_levels[3],
                              TRUE ~ paste0("Not tested; self-reported status: ", label_code(hiv_positive_raw))))
hiv_asc_tab <- bind_rows(hiv_asc, hiv_asc %>% mutate(site = "Overall")) %>%
  count(site, category) %>% group_by(site) %>%
  mutate(cell = sprintf("%d (%.1f%%)", n, 100 * n / sum(n))) %>% ungroup() %>%
  select(-n) %>%
  tidyr::pivot_wider(names_from = site, values_from = cell, values_fill = "0 (0.0%)") %>%
  arrange(match(category, hiv_cat_levels), category) %>%
  select(category, Overall, everything())
print(hiv_asc_tab)
write_out(hiv_asc_tab, "02_predictor_audit", "hiv_ascertainment_by_site.csv")

# ---- Continuous predictors: range and implausible values -----------------------
cont <- bind_rows(lapply(c("age", "height"), function(v) {
  r <- suppressWarnings(as.numeric(d[[paste0(v, "_raw")]]))
  bind_rows(lapply(c("Overall", sort(unique(d$site))), function(g) {
    k <- if (g == "Overall") rep(TRUE, nrow(d)) else d$site == g
    data.frame(variable = v, site = g, n = sum(k), missing = sum(is.na(r[k])),
               min = min(r[k], na.rm = TRUE), median = median(r[k], na.rm = TRUE), max = max(r[k], na.rm = TRUE),
               implausible_set_to_missing = sum(!is.na(r[k]) & is.na(d[[v]][k])))
  }))
}))
write_out(cont, "02_predictor_audit", "continuous_predictor_ranges.csv")

# ---- SES: submitted variable compared with the corrected within-site quintile ---
ses_vars <- intersect(c("ses_quintile_submitted", "ses_pooled_ntile", "ses_hous_quintile", "ses_quintile"), names(d))
ses_dist <- bind_rows(lapply(ses_vars, function(v) category_by_site(d, v))) %>%
  mutate(variable = recode(variable,
                           ses_quintile_submitted = "Submitted (SES_tertiles)",
                           ses_pooled_ntile = "Pooled ntile(ses_c, 5)",
                           ses_hous_quintile = "hous_ses_quintiles",
                           ses_quintile = "Corrected, within-site quintile"))
write_out(ses_dist, "02_predictor_audit", "ses_versions_by_site.csv")
ses_cross <- d %>% count(site, submitted = ses_quintile_submitted, corrected = ses_quintile) %>%
  tidyr::pivot_wider(names_from = corrected, values_from = n, values_fill = 0, names_prefix = "corrected_Q")
write_out(ses_cross, "02_predictor_audit", "ses_submitted_vs_corrected_by_site.csv")
ses_score <- d %>% group_by(site, ses_quintile) %>%
  summarise(n = n(), score_min = min(ses_score), score_median = median(ses_score), score_max = max(ses_score))
print(ses_score, n = 30)
write_out(ses_score, "02_predictor_audit", "ses_score_range_by_corrected_quintile.csv")

# ---- Summary of coding errors found ---------------------------------------------
summary_tab <- raw_tab %>% filter(site == "Overall", submitted != corrected) %>%
  group_by(variable, raw_code, submitted, corrected) %>% summarise(n = sum(n)) %>% ungroup()
if (nrow(summary_tab) == 0) cat("  No categorical coding differences between submission and correction\n")
print(summary_tab)
write_out(summary_tab, "02_predictor_audit", "coding_errors_found.csv")
cat(">>> 02 done\n")
