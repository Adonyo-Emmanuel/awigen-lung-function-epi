# =============================================================================
# 10_publication_tables.R
# Builds the publishable supplementary tables with gtsummary and flextable from the
# corrected analytical sample.
# Primary analysis (00_config.R): ATS/ERS 150 mL sample, airflow obstruction
# (FEV1/FVC < LLN) and restrictive spirometric pattern (FVC < LLN with FEV1/FVC >= LLN)
# under GLI-Global.
#
# Table numbers come from supp_tab in 00_config.R (order of first citation in the
# manuscript); titles carry tags such as {ST:characteristics}. The tables are written
# in files of consecutive numbers defined by supp_files in 00_config.R.
#
# Part 1: characteristics by site, univariable and multivariable models.
# Part 2: reviewer-requested analyses, from the CSV outputs of scripts 02, 05, 06 and 08
#   (rerun them first), including the multimorbidity table.
# Part 3: case definition, reference equation and QC grid; effect-size replication.
# Part 4: healthy-subset calibration tables (Z1-Z3, outside the supplement numbering).
#
# The estimates are the same as in 03_main_models/*.csv, which serve as the check.
# Inputs : 00_local_data/analysis_cohort_*.rds; CSV outputs of scripts 02, 05, 06 and 08
# Outputs: 10_publication_tables/AWIGen_quality_control_tables_S1_S4_<date>.docx
#          10_publication_tables/AWIGen_supplementary_tables_S6_S17_<date>.docx
#          10_publication_tables/AWIGen_sensitivity_tables_S18_S26_<date>.docx
#          10_publication_tables/AWIGen_healthy_subset_zscores_<date>.docx
#          (Supplementary Table S5 is written by script 11 to the same folder)
# Requires gtsummary (>= 2.0), flextable and officer
# =============================================================================

source("R/00_config.R")
suppressPackageStartupMessages({
  library(gtsummary)
  library(flextable)
  library(officer)
})
cat("\n>>> 10 PUBLICATION TABLES\n")
theme_gtsummary_compact(font_size = 8)
# One font for every table, title and note, matching the manuscript (Calibri)
table_font <- "Calibri"
set_flextable_defaults(font.family = table_font)

# ---- Outcome names: change here only, so every table uses the same terms ------
outcome_labels <- c(
  fev1 = "FEV₁ (L)",
  fvc = "FVC (L)",
  fev1_fvc = "FEV₁/FVC",
  airflow_obstruction = "Airflow obstruction",
  lung_restriction = "Restrictive spirometric pattern",
  obstruction_fixed = "Airflow obstruction",
  low_fvc_pct80 = "Restrictive spirometric pattern"
)
# Primary definitions (GLI-Global, 00_config.R), stated in every title that uses them
primary_def <- c(airflow_obstruction = "FEV₁/FVC <LLN, GLI-Global",
                 lung_restriction = "FVC <LLN with FEV₁/FVC ≥LLN, GLI-Global")
# Row labels in every table follow one format: "Outcome; definition (equation)"
row_def <- c(airflow_obstruction = "FEV₁/FVC <LLN (GLI-Global)",
             lung_restriction = "FVC <LLN with FEV₁/FVC ≥LLN (GLI-Global)")

# ---- Confidentiality: counts below 5 are shown as "<5" (with no percentage) ----
small_n <- 5
suppress_cells <- function(x) {
  x <- as.character(x)
  n <- suppressWarnings(as.numeric(gsub(",", "", sub("^\\s*([0-9][0-9,]*)(\\s.*|/.*)?$", "\\1", x))))
  is_count <- grepl("^\\s*[0-9][0-9,]*(\\s|/|$)", x)
  ifelse(!is.na(x) & is_count & !is.na(n) & n < small_n, "<5", x)
}
fmt_n <- function(n) ifelse(n < small_n, "<5", format(n, big.mark = ",", trim = TRUE))
note_small <- "Counts below 5 are shown as <5 to protect participant confidentiality."

landscape <- prop_section(page_size = page_size(orient = "landscape"),
                          page_margins = page_mar(top = 0.6, bottom = 0.6, left = 0.6, right = 0.6))

# Writes a list of (table, title, note) to one landscape Word file; a table is a
# gtsummary object or a flextable
write_tables <- function(tables, stem) {
  doc <- read_docx()
  for (i in seq_along(tables)) {
    ft <- tables[[i]][[1]]
    if (inherits(ft, "gtsummary")) ft <- as_flex_table(ft)
    fs <- 8   # one body size for every supplementary table (titles 10, notes 8)
    ft <- ft %>% font(fontname = table_font, part = "all") %>% fontsize(size = fs, part = "all") %>%
      padding(padding.top = 1, padding.bottom = 1, part = "all") %>%
      line_spacing(space = 1, part = "all") %>%
      autofit() %>% set_table_properties(layout = "fixed")
    w <- dim(ft)$widths
    if (length(tables[[i]]) >= 4) {
      # fixed widths: first columns as given (inches), the rest share the remaining page width equally
      fw <- tables[[i]][[4]]; k <- length(fw)
      w <- if (k == length(w)) fw else c(fw, rep((10.2 - sum(fw)) / (length(w) - k), length(w) - k))
      ft <- width(ft, width = w)
    } else {
      ft <- width(ft, width = w * min(1, 10.2 / sum(w)))   # fit the landscape page (10.2 in of text width)
    }
    title <- supp_fill(tables[[i]][[2]]); note <- supp_fill(tables[[i]][[3]])
    doc <- doc %>%
      body_add_fpar(fpar(ftext(title, fp_text(bold = TRUE, font.size = 10, font.family = table_font)))) %>%
      body_add_flextable(ft) %>%
      body_add_fpar(fpar(ftext(note, fp_text(font.size = 8, font.family = table_font))))
    if (i < length(tables)) doc <- body_add_break(doc)
  }
  doc <- body_set_default_section(doc, landscape)
  f <- out_path("10_publication_tables", paste0(stem, "_", format(Sys.Date(), "%Y%m%d"), ".docx"))
  print(doc, target = f)
  cat("  wrote", f, "\n")
}


# ---- Tables S2 to S10 for each analysis dataset ------------------------------------
# Primary: ATS/ERS 150 mL dataset (N = 1,060); sensitivity: 250 mL criterion (N = 1,619),
# both built by script 05.
all_tabs <- list()   # every supplementary table, written by consecutive number after Part 3
qc_sets <- c("150" = "ATS/ERS 150 mL repeatability criterion")   # 250 mL results are in Tables S15-S17 and S21-S25
for (qc_set in names(qc_sets)) {
  cat("  Main analysis tables,", qc_sets[[qc_set]], "\n")
  # ---- Analysis data with display labels -------------------------------------------
  cohort <- readRDS(file.path(local_dir, paste0("analysis_cohort_", qc_set, ".rds")))
  yes_no <- function(x) factor(as.character(x), levels = c("0", "1"), labels = c("No", "Yes"))

  # Test date and weight from the selection-process QC output (not in the regression file)
  qc_extra <- read_any(files$nhanes_main, sep = "\t") %>%
    mutate(study_id = std_id(patient_id)) %>% distinct(study_id, .keep_all = TRUE) %>%
    select(study_id, any_of(c("test_date", "weight")))
  cohort <- cohort %>% left_join(qc_extra, by = "study_id")
  # Weight (kg) from the AWI-Gen wave 2 data (anth_weight) where the QC output has none;
  # values outside 20-300 kg (including codes such as -999) are treated as missing
  if (!"weight" %in% names(cohort)) {
    w2w <- data.table::fread(files$wave2_main, select = c("study_id", "anth_weight"), colClasses = "character") %>%
      as.data.frame() %>% mutate(study_id = std_id(study_id), weight = suppressWarnings(as.numeric(anth_weight))) %>%
      mutate(weight = ifelse(!is.na(weight) & weight >= 20 & weight <= 300, weight, NA_real_)) %>%
      distinct(study_id, .keep_all = TRUE) %>% select(study_id, weight)
    cohort <- cohort %>% left_join(w2w, by = "study_id")
  }

  # GLI-Global predicted values and LLNs for FEV1, FVC and FEV1/FVC (primary equation),
  # with rspiro. GLI-Global has no PEF equation, so PEF uses NHANES III (African American);
  # rspiro predicts PEF in L/s, converted to L/min before % predicted is calculated.
  g <- rspiro_gender(cohort$sex); a <- as.numeric(cohort$age); h <- as.numeric(cohort$height)
  gl <- function(f, param) suppressWarnings(f(a, h, g, param = param))
  nh <- function(f, param) f(a, h, g, 2, param = param)
  cohort <- cohort %>% mutate(
    pred_fev1 = gl(pred_GLIgl, "FEV1"), pred_fvc = gl(pred_GLIgl, "FVC"),
    pred_ratio = gl(pred_GLIgl, "FEV1FVC"), pred_pef = 60 * nh(pred_NHANES3, "PEF"),
    lln_fev1 = gl(LLN_GLIgl, "FEV1"), lln_fvc = gl(LLN_GLIgl, "FVC"),
    lln_ratio = gl(LLN_GLIgl, "FEV1FVC"), lln_pef = 60 * nh(LLN_NHANES3, "PEF"),
    pct_fev1 = 100 * fev1 / pred_fev1, pct_fvc = 100 * fvc / pred_fvc,
    pct_ratio = 100 * fev1_fvc / pred_ratio, pct_pef = 100 * as.numeric(pef) / pred_pef)

  d <- cohort %>%
    mutate(
      site = factor(site, levels = c("Agincourt", "DIMAMO", "Soweto", "Nanoro")),   # South African sites together (reviewer 2, comment 9)
      gene_site = relevel(factor(site_name(gene_site)), ref = "Soweto"),
      age = as.numeric(age),
      height = as.numeric(height),
      height_dm = height * 10,
      pef = as.numeric(pef),
      across(any_of("weight"), ~ suppressWarnings(as.numeric(.x))),
      across(any_of("test_date"), ~ as.Date(substr(as.character(.x), 1, 10))),
      sex = factor(as.character(sex), levels = c("0", "1"), labels = c("Female", "Male")),
      tobacco_use = factor(as.character(tobacco_use), levels = c("0", "1"), labels = c("Never-smoked", "Ever-smoked")),
      ses_quintile = as.numeric(ses_quintile),
      ses_quintile_cat = factor(ses_quintile, levels = 1:5,
                                labels = c("1 (lowest)", "2", "3", "4", "5 (highest)")),
      solid_fuel_exposure = factor(as.character(solid_fuel_exposure), levels = c("0", "1", "2"),
                                   labels = c("No solid fuel use", "Solid fuel use with kitchen ventilation",
                                              "Solid fuel use with no kitchen ventilation")),
      across(c(tb, diabetes, cardio_current, hypertension, ckd, hiv_status), yes_no),
      hiv_display = factor(ifelse(is.na(hiv_status), "Not tested", as.character(hiv_status)),
                           levels = c("No", "Yes", "Not tested"),
                           labels = c("Negative", "Positive", "Not tested")),
      quality_grade = factor(quality_grade),
      airflow_obstruction_cat = yes_no(airflow_obstruction),
      lung_restriction_cat = yes_no(lung_restriction),
      obstruction_cat = yes_no(obstruction_fixed),
      gold2plus_cat = factor(ifelse(is.na(gold_gliglobal), NA, ifelse(gold_gliglobal %in% c("GOLD 2", "GOLD 3", "GOLD 4"), "Yes", "No")),
                             levels = c("No", "Yes")),
      across(c(starts_with("copd_lln_"), starts_with("restriction_pct80_"), starts_with("fvc_lln_")),
             yes_no, .names = "{.col}_cat"),
      across(starts_with("gold_"), ~ factor(.x, levels = c("No obstruction", "GOLD 1", "GOLD 2", "GOLD 3", "GOLD 4")),
             .names = "{.col}_cat"),
      airflow_obstruction = as.integer(airflow_obstruction),
      lung_restriction = as.integer(lung_restriction),
      obstruction_fixed = as.integer(obstruction_fixed),
      low_fvc_pct80 = as.integer(low_fvc_pct80)
    )

  # HIV models are restricted to the South African sites (HIV status was not ascertained
  # in Burkina Faso); the characteristics table still shows HIV status at every site
  d$hiv_status[!as.character(d$site) %in% c("Agincourt", "DIMAMO", "Soweto")] <- NA

  var_labels <- list(
    test_date = "Date of spirometry",
    age = "Age (years)",
    height = "Height (m)",
    height_dm = "Height (per 10 cm increase)",
    weight = "Weight (kg)",
    sex = "Sex",
    tobacco_use = "Smoking status",
    gene_site = "Study site",
    ses_quintile = "SES quintile (per quintile increase)",
    ses_quintile_cat = "SES quintile",
    solid_fuel_exposure = "Solid fuel exposure",
    tb = "Prior tuberculosis",
    diabetes = "Diabetes",
    cardio_current = "Cardiovascular disease",
    hypertension = "Hypertension",
    ckd = "Chronic kidney disease",
    hiv_status = "HIV status",
    hiv_display = "HIV status",
    fev1 = paste("Best", outcome_labels[["fev1"]]),
    fvc = paste("Best", outcome_labels[["fvc"]]),
    fev1_fvc = outcome_labels[["fev1_fvc"]],
    pef = "Best PEF (L/min)",
    pred_fev1 = "Predicted FEV₁ (L)", pred_fvc = "Predicted FVC (L)",
    pred_ratio = "Predicted FEV₁/FVC", pred_pef = "Predicted PEF (L/min)",
    pct_fev1 = "% predicted FEV₁", pct_fvc = "% predicted FVC",
    pct_ratio = "% predicted FEV₁/FVC", pct_pef = "% predicted PEF",
    lln_fev1 = "LLN FEV₁ (L)", lln_fvc = "LLN FVC (L)",
    lln_ratio = "LLN FEV₁/FVC", lln_pef = "LLN PEF (L/min)",
    quality_grade = "ATS/ERS-based quality grade",
    airflow_obstruction_cat = paste0(outcome_labels[["airflow_obstruction"]], "; ", row_def[["airflow_obstruction"]]),
    lung_restriction_cat = paste0(outcome_labels[["lung_restriction"]], "; ", row_def[["lung_restriction"]]),
    airflow_obstruction = outcome_labels[["airflow_obstruction"]],
    lung_restriction = outcome_labels[["lung_restriction"]],
    obstruction_cat = "Airflow obstruction; FEV₁/FVC <0.70",
    gold2plus_cat = "GOLD 2 or higher (GLI-Global)",
    obstruction_fixed = outcome_labels[["obstruction_fixed"]],
    copd_lln_nhanes3_cat = "Airflow obstruction; FEV\u2081/FVC <LLN (NHANES III African American)",
    copd_lln_gli2012_cat = "Airflow obstruction; FEV\u2081/FVC <LLN (GLI-2012 African American)",
    copd_lln_gli2012other_cat = "Airflow obstruction; FEV\u2081/FVC <LLN (GLI-2012 Other)",
    copd_lln_gliglobal_cat = "Airflow obstruction; FEV\u2081/FVC <LLN (GLI-Global)",
    gold_gli2012other_cat = "GOLD stage (GLI-2012 Other)",
    restriction_pct80_gli2012other_cat = "Restrictive spirometric pattern; FVC <80% predicted with FEV\u2081/FVC \u22650.70 (GLI-2012 Other)",
    fvc_lln_gli2012other_cat = "Restrictive spirometric pattern; FVC <LLN regardless of FEV\u2081/FVC (GLI-2012 Other)",
    fvc_lln_preserved_gli2012other_cat = "Restrictive spirometric pattern; FVC <LLN with FEV\u2081/FVC \u2265LLN (GLI-2012 Other)",
    gold_gli2012_cat = "GOLD stage (GLI-2012 African American)",
    gold_gliglobal_cat = "GOLD stage (GLI-Global)",
    restriction_pct80_gli2012_cat = "Restrictive spirometric pattern; FVC <80% predicted with FEV\u2081/FVC \u22650.70 (GLI-2012 African American)",
    restriction_pct80_gliglobal_cat = "Restrictive spirometric pattern; FVC <80% predicted with FEV\u2081/FVC \u22650.70 (GLI-Global)",
    fvc_lln_nhanes3_cat = "Restrictive spirometric pattern; FVC <LLN regardless of FEV\u2081/FVC (NHANES III African American)",
    fvc_lln_gli2012_cat = "Restrictive spirometric pattern; FVC <LLN regardless of FEV\u2081/FVC (GLI-2012 African American)",
    fvc_lln_gliglobal_cat = "Restrictive spirometric pattern; FVC <LLN regardless of FEV\u2081/FVC (GLI-Global)",
    fvc_lln_preserved_nhanes3_cat = "Restrictive spirometric pattern; FVC <LLN with FEV\u2081/FVC \u2265LLN (NHANES III African American)",
    fvc_lln_preserved_gli2012_cat = "Restrictive spirometric pattern; FVC <LLN with FEV\u2081/FVC \u2265LLN (GLI-2012 African American)",
    fvc_lln_preserved_gliglobal_cat = "Restrictive spirometric pattern; FVC <LLN with FEV\u2081/FVC \u2265LLN (GLI-Global)",
    low_fvc_pct80 = outcome_labels[["low_fvc_pct80"]]
  )

  # Regression tables: binary predictors in one row labelled with the reference group,
  # and N given as reference/non-reference, as in the submitted tables
  binary_vars <- c("sex", "tobacco_use", "tb", "diabetes", "cardio_current", "hypertension", "ckd", "hiv_status")
  reg_labels <- modifyList(var_labels, list(
    sex = "Sex (Ref=female)",
    tobacco_use = "Smoking status (Ref=never-smoked)",
    tb = "Prior tuberculosis (Ref=no)",
    diabetes = "Diabetes (Ref=no)",
    cardio_current = "Cardiovascular disease (Ref=no)",
    hypertension = "Hypertension (Ref=no)",
    ckd = "Chronic kidney disease (Ref=no)",
    hiv_status = "HIV status (Ref=negative)"))
  single_row <- function(vars) intersect(binary_vars, vars)

  # Shows reference levels of multi-level predictors as "(Ref=level)"
  mark_reference <- function(t) {
    modify_table_body(t, ~ .x %>% mutate(label = ifelse(!is.na(reference_row) & reference_row & row_type == "level",
                                                       paste0("(Ref=", label, ")"), label)))
  }

  # Wald confidence intervals, consistent with the Wald P values (as in scripts 03 to 06)
wald_tidy <- function(x, exponentiate = FALSE, conf.level = 0.95, ...) {
  tt <- broom::tidy(x, conf.int = FALSE)
  ci <- confint.default(x, level = conf.level)
  tt$conf.low <- ci[tt$term, 1]; tt$conf.high <- ci[tt$term, 2]
  if (exponentiate) tt <- tt %>% mutate(across(c(estimate, conf.low, conf.high), exp))
  tt
}

fmt_p <- function(x) ifelse(is.na(x), NA_character_, ifelse(x < 0.001, sprintf("%.2e", x), sprintf("%.3f", x)))
  fmt_beta <- label_style_number(digits = 3)
  fmt_or <- label_style_number(digits = 2)

  # ---- Table {ST:characteristics}: characteristics by site ----------------------------------------------
  # airflow obstruction and restrictive spirometric pattern under each reference equation (script 05 datasets)
  eq_vars <- intersect(c("copd_lln_nhanes3_cat", "copd_lln_gli2012_cat",
                         "gold_gli2012_cat", "gold_gliglobal_cat",
                         "restriction_pct80_gli2012_cat", "restriction_pct80_gliglobal_cat",
                         "fvc_lln_nhanes3_cat", "fvc_lln_gli2012_cat", "fvc_lln_gliglobal_cat",
                         "fvc_lln_preserved_nhanes3_cat", "fvc_lln_preserved_gli2012_cat"),
                       names(d))
  cont_vars <- intersect(c("age", "height", "weight", "fev1", "fvc", "fev1_fvc", "pef",
                           "pred_fev1", "pred_fvc", "pred_ratio", "pred_pef",
                           "pct_fev1", "pct_fvc", "pct_ratio", "pct_pef",
                           "lln_fev1", "lln_fvc", "lln_ratio", "lln_pef"), names(d))
  cat_vars <- c("sex", "tobacco_use", "ses_quintile_cat", "solid_fuel_exposure", "tb", "diabetes",
                "cardio_current", "hypertension", "ckd", "hiv_display", "quality_grade",
                "airflow_obstruction_cat", "lung_restriction_cat", "obstruction_cat", "gold_gliglobal_cat", "gold2plus_cat", eq_vars)
  s2_order <- c(intersect("test_date", names(d)), "sex", "tobacco_use", "age", "height",
                intersect("weight", names(d)), "ses_quintile_cat", "solid_fuel_exposure",
                "tb", "diabetes", "cardio_current", "hypertension", "ckd", "hiv_display",
                setdiff(cont_vars, c("age", "height", "weight")),
                "quality_grade", "airflow_obstruction_cat", "lung_restriction_cat",
                "obstruction_cat", "gold_gliglobal_cat", "gold2plus_cat", eq_vars)
  digits_cont <- c(age = 1, height = 2, weight = 1, fev1 = 2, fvc = 2, fev1_fvc = 3, pef = 1,
                   pred_fev1 = 2, pred_fvc = 2, pred_ratio = 3, pred_pef = 1,
                   pct_fev1 = 1, pct_fvc = 1, pct_ratio = 1, pct_pef = 1,
                   lln_fev1 = 2, lln_fvc = 2, lln_ratio = 3, lln_pef = 1)
  t_s2 <- d %>%
    select(site, all_of(s2_order)) %>%
    tbl_summary(
      by = site,
      label = var_labels[s2_order],
      type = c(list(all_of(cont_vars) ~ "continuous2", all_of(cat_vars) ~ "categorical"),
               if ("test_date" %in% names(d)) list(test_date ~ "continuous") else list()),
      statistic = c(list(all_continuous2() ~ c("{min} to {max}", "{mean} ({sd})", "{median} ({p25}, {p75})"),
                         all_categorical() ~ "{n} ({p}%)"),
                    if ("test_date" %in% names(d)) list(test_date ~ "{min} to {max}") else list()),
      digits = c(lapply(cont_vars, function(v) as.formula(paste0(v, " ~ ", digits_cont[[v]]))),
                 list(all_categorical() ~ c(0, 1))),
      missing = "ifany", missing_text = "Missing"
    ) %>%
    add_overall(last = FALSE) %>%
    modify_table_body(~ .x %>% mutate(across(starts_with("stat_"), ~ ifelse(
      var_type %in% c("categorical", "dichotomous") | row_type == "missing", suppress_cells(.x), .x)))) %>%
    bold_labels()
  # HIV status was ascertained at the South African sites only (AE-03). Nanoro cells show
  # "\u2013" (not ascertained), and Overall shows n/N (%) over the South African sites.
  hiv_sites <- c("Agincourt", "DIMAMO", "Soweto")
  site_lv <- if (is.factor(d$site)) levels(droplevels(d$site)) else sort(unique(as.character(d$site)))
  stat_of <- setNames(paste0("stat_", seq_along(site_lv)), site_lv)
  hiv_sa <- as.character(d$hiv_display[as.character(d$site) %in% hiv_sites])
  hiv_nN <- function(n, N) ifelse(n < small_n, paste0("<5/", fmt_n(N)),
                                  sprintf("%s/%s (%.1f%%)", fmt_n(n), fmt_n(N), 100 * n / N))
  t_s2 <- t_s2 %>% modify_table_body(~ {
    tb <- .x
    k <- tb$variable == "hiv_display" & tb$row_type == "level"
    for (s in setdiff(site_lv, hiv_sites)) tb[[stat_of[[s]]]][k] <- "\u2013"
    tb$stat_0[k] <- vapply(tb$label[k], function(l) hiv_nN(sum(hiv_sa == l), length(hiv_sa)), character(1))
    tb[!(tb$variable == "hiv_display" & tb$row_type == "missing"), ]
  })

  # ---- Tables S3 to S5: univariable models ------------------------------------------------
  uni_predictors <- c("age", "height_dm", "sex", "tobacco_use", "ses_quintile", "gene_site",
                      "solid_fuel_exposure", "tb", "diabetes", "cardio_current", "hypertension", "ckd", "hiv_status")
  uni_logistic_predictors <- replace(uni_predictors, uni_predictors == "height", "height_dm")

  # N for a binary predictor as reference/non-reference among participants in that model
  ref_split_n <- function(outcome, v) {
    ok <- !is.na(d[[outcome]]) & !is.na(d[[v]])
    lv <- levels(d[[v]])
    paste0(fmt_n(sum(d[[v]][ok] == lv[1])), "/", fmt_n(sum(d[[v]][ok] == lv[2])))
  }

  uv <- function(outcome, logistic = FALSE) {
    preds <- if (logistic) uni_logistic_predictors else uni_predictors
    dd <- d %>% select(all_of(c(outcome, preds)))
    t <- if (logistic) {
      tbl_uvregression(dd, method = glm, y = outcome, include = all_of(preds), tidy_fun = wald_tidy,
                       method.args = list(family = binomial), exponentiate = TRUE,
                       label = reg_labels[preds], show_single_row = all_of(single_row(preds)),
                       pvalue_fun = fmt_p, estimate_fun = fmt_or)
    } else {
      tbl_uvregression(dd, method = lm, y = outcome, include = all_of(preds), tidy_fun = wald_tidy,
                       label = reg_labels[preds], show_single_row = all_of(single_row(preds)),
                       pvalue_fun = fmt_p, estimate_fun = fmt_beta)
    }
    splits <- setNames(vapply(single_row(preds), function(v) ref_split_n(outcome, v), ""), single_row(preds))
    t %>%
      add_n(location = c("label", "level")) %>%
      modify_table_body(~ .x %>%
        mutate(n_display = ifelse(variable %in% names(splits) & row_type == "label", splits[variable],
                                  suppress_cells(ifelse(is.na(stat_n), NA, format(stat_n, big.mark = ",", trim = TRUE))))) %>%
        relocate(n_display, .before = estimate)) %>%
      modify_column_unhide(columns = n_display) %>%
      modify_column_hide(columns = stat_n) %>%
      modify_header(n_display = "**N**") %>%
      modify_table_styling(columns = c("estimate", "conf.low", "p.value"),
                           rows = !is.na(p.value) & p.value < 0.05, text_format = "bold") %>%
      mark_reference() %>%
      bold_labels()
  }

  t_s3 <- tbl_merge(lapply(c("fev1", "fvc", "fev1_fvc"), uv),
                    tab_spanner = paste0("**", outcome_labels[c("fev1", "fvc", "fev1_fvc")], "**")) %>%
    # the three outcomes share the same participants, so one N column is shown
    modify_column_hide(columns = c(n_display_2, n_display_3)) %>%
    modify_spanning_header(n_display_1 ~ NA)
  t_s4 <- uv("airflow_obstruction", logistic = TRUE)
  t_s5 <- uv("lung_restriction", logistic = TRUE)

  # ---- Tables S6 to S10: multivariable models ------------------------------------------
  exposure_names <- c(solid_fuel_exposure = "Solid fuel exposure", tb = "TB", diabetes = "Diabetes",
                      cardio_current = "CVD", hypertension = "Hypertension", ckd = "CKD",
                      hiv_status = "HIV status")

  mv_table <- function(outcome, logistic = FALSE) {
    base <- base_covariates
    base[base == "height"] <- "height_dm"   # height per 10 cm in every model
    models <- c(list("Base model" = base),
                setNames(lapply(names(exposure_names), function(x) c(base, x)),
                         paste("Base model +", exposure_names)))
    tbls <- lapply(models, function(terms) {
      f <- as.formula(paste(outcome, "~", paste(terms, collapse = " + ")))
      fit <- if (logistic) glm(f, data = d, family = binomial()) else lm(f, data = d)
      t <- tbl_regression(fit, exponentiate = logistic, label = reg_labels[terms], tidy_fun = wald_tidy,
                          show_single_row = all_of(single_row(terms)),
                          estimate_fun = if (logistic) fmt_or else fmt_beta, pvalue_fun = fmt_p)
      t <- if (logistic) {
        add_glance_table(t, include = "nobs", label = list(nobs ~ "Overall N"),
                         fmt_fun = list(nobs ~ label_style_number(digits = 0)))
      } else {
        add_glance_table(t, include = c("nobs", "r.squared"),
                         label = list(nobs ~ "Overall N", r.squared ~ "R²"),
                         fmt_fun = list(nobs ~ label_style_number(digits = 0),
                                        r.squared ~ label_style_number(digits = 3)))
      }
      t %>% mark_reference() %>%
        # one cell per model, "estimate [95% CI]", bold where P < 0.05
        modify_column_merge(pattern = "{estimate} [{conf.low}, {conf.high}]", rows = !is.na(conf.low)) %>%
        modify_table_styling(columns = "estimate", rows = !is.na(p.value) & p.value < 0.05,
                             text_format = "bold") %>%
        modify_column_hide(columns = "p.value") %>%
        modify_header(estimate = if (logistic) "**OR [95% CI]**" else "**Beta [95% CI]**")
    })
    tbl_merge(tbls, tab_spanner = paste0("**", names(models), "**")) %>%
      # N and R\u00b2 rows at the bottom, below the exposure rows
      modify_table_body(~ dplyr::arrange(.x, .x$row_type == "glance_statistic")) %>%
      bold_labels()
  }

  t_s6 <- mv_table("fev1")
  t_s7 <- mv_table("fvc")
  t_s8 <- mv_table("fev1_fvc")
  t_s9 <- mv_table("airflow_obstruction", logistic = TRUE)
  t_s10 <- mv_table("lung_restriction", logistic = TRUE)

  # ---- Write one Word document -------------------------------------------------------------
  note_mv <- paste(
    "Base models include age, height, sex, smoking status, study site (Ref = Soweto) and SES",
    "(within-site quintile of the household asset score, modelled per quintile increase).",
    "Each further column adds one exposure to the base model, so N varies with data completeness.",
    "HIV status is from self-reported known positive status or voluntary testing at AWI-Gen wave 2;",
    "HIV models are restricted to the South African sites, and participants who were not tested are excluded.",
    "Bold denotes P<0.05.")
  note_uni <- paste("N is the number of participants in each model; for binary predictors it is given as reference group/comparison group,",
                    "and for multi-level predictors by level. The HIV model is restricted to the South African sites.",
                    "P values below 0.001 are shown in scientific notation. Bold denotes P<0.05.", note_small)

  tables <- list(
    list(t_s2, "Table {ST:characteristics} Characteristics of the main analysis sample by study site.",
         paste("Data are n (%), or minimum to maximum, mean (SD) and median (25th, 75th percentile);",
               "n/N (%) is shown where the denominator differs from the column N.",
               "Predicted values, % predicted and LLN use the GLI-Global equations unless another equation is named;",
               "PEF uses NHANES III (African American), as GLI-Global has no PEF equation.",
               "HIV status is from self-reported known positive status or voluntary testing at AWI-Gen wave 2;",
               "\u2013 denotes not ascertained, because HIV testing was not offered in Burkina Faso.", note_small)),
    list(t_s3, paste0("Table {ST:uni_linear} Univariable linear regression for ", outcome_labels[["fev1"]], ", ",
                      outcome_labels[["fvc"]], " and ", outcome_labels[["fev1_fvc"]], " in the main analysis sample."), note_uni),
    list(t_s4, paste0("Table {ST:uni_obstruction} Univariable logistic regression for ", tolower(outcome_labels[["airflow_obstruction"]]),
                      " (", primary_def[["airflow_obstruction"]], ") in the main analysis sample."), note_uni),
    list(t_s5, paste0("Table {ST:uni_restriction} Univariable logistic regression for ", tolower(outcome_labels[["lung_restriction"]]),
                      " (", primary_def[["lung_restriction"]], ") in the main analysis sample."), note_uni),
    list(t_s6, paste("Table {ST:mv_fev1} Multivariable linear regression analyses of", outcome_labels[["fev1"]], "in the main analysis sample."), note_mv),
    list(t_s7, paste("Table {ST:mv_fvc} Multivariable linear regression analyses of", outcome_labels[["fvc"]], "in the main analysis sample."), note_mv),
    list(t_s8, paste("Table {ST:mv_ratio} Multivariable linear regression analyses of", outcome_labels[["fev1_fvc"]], "in the main analysis sample."), note_mv),
    list(t_s9, paste0("Table {ST:mv_obstruction} Multivariable logistic regression analyses of ", tolower(outcome_labels[["airflow_obstruction"]]),
                      " (", primary_def[["airflow_obstruction"]], ") in the main analysis sample."), note_mv),
    list(t_s10, paste0("Table {ST:mv_restriction} Multivariable logistic regression analyses of ", tolower(outcome_labels[["lung_restriction"]]),
                       " (", primary_def[["lung_restriction"]], ") in the main analysis sample."), note_mv)
  )
  # Every title states the dataset
  tables <- lapply(tables, function(x) { x[[2]] <- sub("\\.$", paste0(" (", qc_sets[[qc_set]], ")."), x[[2]]); x })
  all_tabs <- c(all_tabs, tables)
}


# =============================================================================
# PART 2: tables for the reviewer-requested analyses (Tables S11 onwards,
# provisional numbers). Built from the outputs of scripts 02, 05 and 06 and from
# the two analysis datasets of script 05. Each section runs only if its inputs exist.
# Layout rules: big N in the header row with each group; small n in each cell as
# n (%) (or n/N (%) only where N changes within a column); estimates, N and P in
# separate columns; reference groups shown as (Ref=...).
# =============================================================================
read_out <- function(dir, name) {
  f <- file.path(paths$out_dir, dir, name)
  if (file.exists(f)) fread(f, encoding = "UTF-8") %>% as.data.frame() else NULL
}
plain_ft <- function(df, header = names(df)) {
  flextable(df) %>% set_header_labels(values = setNames(as.list(header), names(df))) %>%
    theme_booktabs() %>% bold(part = "header") %>% align(j = -1, align = "center", part = "all") %>%
    align(j = 1, align = "left", part = "all")
}
# Adds a spanning header row above groups of columns: spans = named vector of widths
span_header <- function(ft, spans) {
  ft %>% add_header_row(values = names(spans), colwidths = unname(spans)) %>%
    align(i = 1, align = "center", part = "header") %>% bold(part = "header")
}
sites_order <- c("Overall", "Agincourt", "DIMAMO", "Soweto", "Nanoro")
n_cell <- function(n, N) ifelse(n < small_n, "<5", sprintf("%s (%.1f%%)", fmt_n(n), 100 * n / N))
nN_cell <- function(n, N) ifelse(n < small_n, paste0("<5/", fmt_n(N)), sprintf("%s/%s (%.1f%%)", fmt_n(n), fmt_n(N), 100 * n / N))
hdr_N <- function(site, N) paste0(site, "\n(N=", fmt_n(N), ")")
fmt_est <- function(est, lo, hi, type) ifelse(type == "logistic", sprintf("%.2f (%.2f-%.2f)", est, lo, hi),
                                               sprintf("%.3f (%.3f, %.3f)", est, lo, hi))
equation_labels <- c(GLI_Global = "GLI-Global (race-neutral, main)", NHANES3_AA = "NHANES III (African American)",
                     GLI2012_AA = "GLI-2012 (African American)")
sample_labels <- c(ATS_ERS_2019_150mL = "ATS/ERS 150 mL repeatability criterion (main)", Main = "250 mL repeatability criterion (sensitivity)")
definition_labels <- c(
  airflow_obstruction = paste0("Airflow obstruction; ", row_def[["airflow_obstruction"]]),
  lung_restriction = paste0("Restrictive spirometric pattern; ", row_def[["lung_restriction"]]),
  obstruction_fixed = "Airflow obstruction; FEV₁/FVC <0.70",
  obstruction_lln = "Airflow obstruction; FEV₁/FVC <LLN",
  low_fvc_pct80 = "Restrictive spirometric pattern; FVC <80% predicted with FEV₁/FVC ≥0.70",
  low_fvc_lln_any = "Restrictive spirometric pattern; FVC <LLN regardless of FEV₁/FVC",
  low_fvc_lln_preserved = "Restrictive spirometric pattern; FVC <LLN with FEV₁/FVC ≥LLN",
  fev1 = outcome_labels[["fev1"]], fvc = outcome_labels[["fvc"]], fev1_fvc = outcome_labels[["fev1_fvc"]])
term_label <- function(term) {
  lab <- c(age = "Age (years)", height = "Height (m)", height_dm = "Height (per 10 cm increase)",
           sex1 = "Sex (Ref=female)", tobacco_use1 = "Smoking status (Ref=never-smoked)",
           ses_quintile = "SES quintile (per quintile increase)",
           "Site Agincourt (vs Soweto)" = "Agincourt (Ref=Soweto)", "Site DIMAMO (vs Soweto)" = "DIMAMO (Ref=Soweto)",
           "Site Nanoro (vs Soweto)" = "Nanoro (Ref=Soweto)",
           solid_fuel_exposure1 = "Solid fuel use with kitchen ventilation (Ref=no solid fuel use)",
           solid_fuel_exposure2 = "Solid fuel use with no kitchen ventilation (Ref=no solid fuel use)",
           tb1 = "Prior tuberculosis (Ref=no)", diabetes1 = "Diabetes (Ref=no)",
           cardio_current1 = "Cardiovascular disease (Ref=no)", hypertension1 = "Hypertension (Ref=no)",
           ckd1 = "Chronic kidney disease (Ref=no)", hiv_status1 = "HIV status (Ref=negative)")
  ifelse(term %in% names(lab), lab[term], term)
}
term_order <- c("age", "height", "height_dm", "sex1", "tobacco_use1", "ses_quintile", "Site Agincourt (vs Soweto)", "Site DIMAMO (vs Soweto)", "Site Nanoro (vs Soweto)",
                "solid_fuel_exposure1", "solid_fuel_exposure2", "tb1", "diabetes1", "cardio_current1",
                "hypertension1", "ckd1", "hiv_status1")
note_models <- paste("Estimates for age, height, sex, smoking status, SES and study site are from the base model, which includes all six;",
                     "each exposure was added to the base model separately, so N varies by exposure.",
                     "HIV models are restricted to the South African sites. Wald 95% CIs.",
                     "P values below 0.001 are shown in scientific notation. Bold denotes P<0.05.")
# Model results in long format: rows = outcome and term; for each group (sample or
# equation) three columns N, estimate (95% CI) and P
models_long <- function(m, by, by_labels, outcomes) {
  est_head <- ifelse(all(m$type[m$outcome %in% outcomes] == "logistic"), "OR (95% CI)", "β (95% CI)")
  x <- m %>% filter(outcome %in% outcomes, term %in% term_order, .data[[by]] %in% names(by_labels)) %>%
    mutate(grp = .data[[by]], N = fmt_n(n_model), est = fmt_est(estimate, ci_low, ci_high, type), P = fmt_p(p_value),
           sig = !is.na(p_value) & p_value < 0.05,
           outcome = factor(outcome, levels = outcomes), term_o = match(term, term_order)) %>%
    select(outcome, term, term_o, grp, N, est, P, sig) %>%
    tidyr::pivot_wider(names_from = grp, values_from = c(N, est, P, sig), names_glue = "{grp}__{.value}") %>%
    arrange(outcome, term_o) %>%
    mutate(outcome = definition_labels[as.character(outcome)], term = term_label(term)) %>%
    select(-term_o)
  grps <- intersect(names(by_labels), unique(sub("__.*", "", names(x)[-(1:2)])))
  sig <- x[, paste0(grps, "__sig"), drop = FALSE]
  x <- x[, c("outcome", "term", unlist(lapply(grps, function(g) paste0(g, c("__N", "__est", "__P")))))]
  ft <- plain_ft(x, c("Outcome", "Predictor", rep(c("N", est_head, "P"), length(grps))))
  # bold the estimate (95% CI) and P where P < 0.05
  for (k in seq_along(grps)) {
    rows <- which(sig[[k]] %in% TRUE)
    if (length(rows)) ft <- bold(ft, i = rows, j = 2 + 3 * (k - 1) + 2:3, part = "body")
  }
  ft <- ft %>%
    span_header(c(" " = 2, setNames(rep(3, length(grps)), by_labels[grps]))) %>%
    merge_v(j = 1) %>% valign(j = 1, valign = "top", part = "body") %>%
    align(j = 1:2, align = "left", part = "all")
  ft
}
# Column widths (inches) for model tables with k groups of N, estimate (95% CI) and P
w_models_k <- function(k) {
  g <- if (k <= 2) c(0.6, 1.3, 0.75) else if (k == 3) c(0.5, 1.15, 0.65) else c(0.42, 1.02, 0.5)
  first <- if (k <= 2) c(1.5, 2.4) else if (k == 3) c(1.2, 2.0) else c(0.95, 1.5)
  c(first, rep(g, k))
}
t2 <- list()

# ---- Table {ST:responses_250} Recorded responses of each categorical predictor by study site ------
# Main analysis sample (ATS/ERS 150 mL repeatability criterion); recorded responses are the raw codes
# carried in the analysis cohort by script 01, labelled as in script 02
f250 <- file.path(local_dir, "analysis_cohort_250.rds")   # used by later tables
f150_s4 <- file.path(local_dir, "analysis_cohort_150.rds")
if (file.exists(f150_s4)) {
  c250 <- readRDS(f150_s4)   # object name kept for the code below; this is the main analysis sample
  site_N <- c(Overall = nrow(c250), table(factor(c250$site, levels = sites_order[-1])))
  vlab <- c(sex = "Sex", tobacco_use = "Smoking status", tb = "Prior tuberculosis", diabetes = "Diabetes",
            cardio_current = "Cardiovascular disease", hypertension = "Hypertension", ckd = "Chronic kidney disease",
            solid_fuel_exposure = "Solid fuel exposure")
  label_code <- function(x, binary = TRUE) {
    v <- ifelse(is.na(x), "Missing", as.character(x))
    if (!binary) return(v)
    lab <- ifelse(v %in% names(code_labels), code_labels[v], NA)
    ifelse(v == "Missing", "Missing", ifelse(is.na(lab), v, paste0(lab, " (", v, ")")))
  }
  miss_raw <- setdiff(paste0(names(vlab), "_raw"), names(c250))
  if (length(miss_raw)) stop("Raw response columns missing from analysis_cohort_150.rds: ", paste(miss_raw, collapse = ", "))
  codes <- bind_rows(lapply(names(vlab), function(v) {
    x <- c250 %>% transmute(site = as.character(site),
                            raw_code = label_code(.data[[paste0(v, "_raw")]], binary = v %in% binary_predictors))
    bind_rows(x, x %>% mutate(site = "Overall")) %>%
      count(site, raw_code, name = "n") %>%
      group_by(site) %>% mutate(cell = sprintf("%d (%.1f%%)", n, 100 * n / sum(n))) %>% ungroup() %>%
      select(-n) %>%
      tidyr::pivot_wider(names_from = site, values_from = cell, values_fill = "0 (0.0%)") %>%
      mutate(variable = v)
  }))
  code_order <- c("Yes (1)", "No (0)", "Don't know (2)", "Don't know (9)", "Declined to answer (-8)",
                  "No information (-999)", "Not applicable (-555)", "Missing")
  codes <- codes %>%
    filter(variable %in% names(vlab)) %>%
    mutate(raw_code = case_when(
             variable == "sex" & raw_code == "0" ~ "Female (0)", variable == "sex" & raw_code == "1" ~ "Male (1)",
             variable == "tobacco_use" & raw_code == "No (0)" ~ "Never-smoked (0)",
             variable == "tobacco_use" & raw_code == "Yes (1)" ~ "Ever-smoked (1)",
             variable == "solid_fuel_exposure" & raw_code == "0" ~ "No solid fuel use (0)",
             variable == "solid_fuel_exposure" & raw_code == "1" ~ "Solid fuel use with kitchen ventilation (1)",
             variable == "solid_fuel_exposure" & raw_code == "2" ~ "Solid fuel use with no kitchen ventilation (2)",
             TRUE ~ raw_code),
           ord = match(raw_code, code_order), v_ord = match(variable, names(vlab)), variable = vlab[variable]) %>%
    arrange(v_ord, ord, raw_code) %>%
    select(variable, raw_code, all_of(sites_order)) %>%
    mutate(across(all_of(sites_order), suppress_cells))
  # HIV status: positive (by source), negative and not tested, from the analysis dataset
  sr <- suppressWarnings(as.numeric(c250$hiv_positive_raw)); tr <- suppressWarnings(as.numeric(c250$result_hiv_raw))
  hiv_cat <- case_when(sr %in% 1 ~ "Positive, self-reported known status",
                       tr %in% 1 ~ "Positive, voluntary test at wave 2",
                       tr %in% 0 ~ "Negative, voluntary test at wave 2", TRUE ~ "Not tested")
  hiv_levels <- c("Positive, self-reported known status", "Positive, voluntary test at wave 2",
                  "Negative, voluntary test at wave 2", "Not tested")
  # HIV status was ascertained at the South African sites only (AE-03): other sites show
  # "\u2013" (not ascertained), and Overall shows n/N (%) over the South African sites
  hiv_sites <- c("Agincourt", "DIMAMO", "Soweto")
  in_sa <- as.character(c250$site) %in% hiv_sites
  hiv_tab <- bind_rows(lapply(hiv_levels, function(l) {
    data.frame(variable = "HIV status", raw_code = l,
               as.list(setNames(sapply(sites_order, function(s) {
                 if (s == "Overall") return(nN_cell(sum(hiv_cat[in_sa] == l), sum(in_sa)))
                 if (!s %in% hiv_sites) return("\u2013")
                 k <- as.character(c250$site) == s
                 n_cell(sum(hiv_cat[k] == l), sum(k)) }), sites_order)), check.names = FALSE)
  }))
  n_sr_other <- sum(!in_sa & hiv_cat == "Positive, self-reported known status")
  n_declined <- sum(in_sa & sr %in% -8); n_noinfo <- sum(in_sa & hiv_cat == "Not tested" & sr %in% -999)
  codes <- bind_rows(codes, hiv_tab)
  t2[[length(t2) + 1]] <- list(
    plain_ft(codes, c("Predictor", "Recorded response (code)", hdr_N(names(site_N), site_N))) %>%
      merge_v(j = 1) %>% valign(j = 1, valign = "top", part = "body"),
    "Table {ST:responses_250} Recorded responses of each categorical predictor by study site, main analysis sample (ATS/ERS 150 mL repeatability criterion), n (%).",
    paste0("Codes follow the AWI-Gen codebook: 1 Yes, 0 No, 2 or 9 Don't know, -8 Declined to answer, -999 No information, ",
           "-555 Not applicable (skip logic), blank Missing. Only Yes and No enter the models; every other response is treated as missing. ",
           "Participants reporting a known positive HIV status were not offered testing. ",
           "\u2013 denotes not ascertained, because HIV testing was not offered in Burkina Faso; ",
           "self-reported known positive status recorded for ", fmt_n(n_sr_other), " Nanoro participants was not used in any analysis. ",
           "Overall HIV values are n/N (%) among the South African sites. ",
           "Not tested includes ", fmt_n(n_noinfo), " participants with no information recorded (-999); ",
           fmt_n(n_declined), " declined testing. ",
           "N is the main analysis sample (ATS/ERS 150 mL repeatability criterion). ", note_small))
}

# ---- Table {ST:qc_retention} Participants excluded by the ATS/ERS 150 mL criterion ----------------
sizes <- read_out("05_qc_sensitivity", "sample_size_by_site.csv")
if (!is.null(sizes)) {
  base_n <- sizes %>% filter(sample == "Main") %>% select(site, main)
  tab <- sizes %>% filter(sample != "Main") %>%
    mutate(retained = n_cell(retained, main), excluded = n_cell(excluded, main)) %>%
    select(site, retained, excluded) %>%
    tidyr::pivot_longer(-site, names_to = "row", values_to = "cell") %>%
    tidyr::pivot_wider(names_from = site, values_from = cell) %>%
    mutate(row = ifelse(row == "retained", "Retained", "Excluded")) %>%
    select(row, all_of(sites_order))
  t2[[length(t2) + 1]] <- list(
    plain_ft(tab, c("ATS/ERS 150 mL repeatability criterion", hdr_N(sites_order, base_n$main[match(sites_order, base_n$site)]))),
    "Table {ST:qc_retention} Participants retained and excluded by the ATS/ERS 150 mL repeatability criterion, by study site, n (%).",
    paste("The criterion requires at least 2 acceptable manoeuvres with the two largest FEV₁ and FVC values each within 150 mL.",
          "N is the sensitivity analysis sample (250 mL repeatability criterion).", note_small))
}

# ---- Table {ST:qc_grades} Distribution of spirometer software quality grades ----------------------------------
grades <- read_out("05_qc_sensitivity", "grades_kept_by_definition_and_site.csv")
if (!is.null(grades)) {
  gcell <- function(n, tot) ifelse(n == 0, "—", nN_cell(n, tot))
  tab <- grades %>% group_by(site) %>%
    mutate(main = gcell(n, sum(n)), strict = gcell(kept_ATS2019_150mL, sum(kept_ATS2019_150mL))) %>% ungroup() %>%
    select(site, quality_grade, main, strict) %>%
    tidyr::pivot_longer(c(main, strict), names_to = "sample", values_to = "cell") %>%
    tidyr::pivot_wider(names_from = site, values_from = cell) %>%
    mutate(sample = ifelse(sample == "main", sample_labels[["Main"]], sample_labels[["ATS_ERS_2019_150mL"]])) %>%
    arrange(sample != sample_labels[["ATS_ERS_2019_150mL"]], quality_grade) %>%
    select(sample, quality_grade, all_of(sites_order))
  t2[[length(t2) + 1]] <- list(
    plain_ft(tab, c("Repeatability criterion", "ATS/ERS-based quality grade", sites_order)) %>% merge_v(j = 1) %>% valign(j = 1, valign = "top", part = "body"),
    "Table {ST:qc_grades} Distribution of ATS/ERS-based quality grades under the 250 mL and ATS/ERS 150 mL repeatability criteria, by study site, n/N (%).",
    paste("— none in this grade. Grades are ATS/ERS-based, as implemented in the spirometer software, and are defined as",
          "A, at least three acceptable manoeuvres with the two largest FEV₁ and FVC values within 100 mL;",
          "B, at least three acceptable manoeuvres within 150 mL; C, at least two acceptable manoeuvres within 200 mL;",
          "C2, two acceptable manoeuvres within 150 mL; D1, at least two acceptable manoeuvres not reproducible to grade C;",
          "D2, only one acceptable manoeuvre; F, no acceptable manoeuvre.",
          note_small))
}

# ---- Table {ST:qc_excluded} Characteristics of retained and excluded participants ----------------
if (file.exists(f250)) {
  c250 <- readRDS(f250)
  x <- c250 %>% mutate(
    group = factor(ifelse(qc_150ml, "Retained", "Excluded"), levels = c("Retained", "Excluded")),
    age = as.numeric(age), height = as.numeric(height),
    sex = factor(as.character(sex), levels = c("0", "1"), labels = c("Female", "Male")),
    tobacco_use = factor(as.character(tobacco_use), levels = c("0", "1"), labels = c("Never-smoked", "Ever-smoked")),
    site = factor(site, levels = sites_order[-1]),
    copd = factor(airflow_obstruction, levels = c(0, 1), labels = c("No", "Yes")),
    restriction = factor(lung_restriction, levels = c(0, 1), labels = c("No", "Yes")))
  t14 <- x %>% select(group, site, age, sex, height, tobacco_use, copd, restriction) %>%
    tbl_summary(by = group,
                label = list(site ~ "Study site", age ~ "Age (years)", sex ~ "Sex", height ~ "Height (m)",
                             tobacco_use ~ "Smoking status", copd ~ definition_labels[["airflow_obstruction"]],
                             restriction ~ definition_labels[["lung_restriction"]]),
                type = list(c(age, height) ~ "continuous2", c(copd, restriction) ~ "categorical"),
                statistic = list(all_continuous2() ~ c("{min} to {max}", "{mean} ({sd})", "{median} ({p25}, {p75})"),
                                 all_categorical() ~ "{n} ({p}%)"),
                digits = list(age ~ 1, height ~ 2, all_categorical() ~ c(0, 1)), missing = "no") %>%
    add_overall(last = FALSE) %>%
    modify_table_body(~ .x %>% mutate(across(starts_with("stat_"), ~ ifelse(
      var_type %in% c("categorical", "dichotomous"), suppress_cells(.x), .x)))) %>%
    bold_labels()
  t2[[length(t2) + 1]] <- list(t14,
    "Table {ST:qc_excluded} Characteristics of participants retained and excluded by the ATS/ERS 150 mL repeatability criterion.",
    paste("Data are n (%), or minimum to maximum, mean (SD) and median (25th, 75th percentile).", note_small))
}

# ---- Table {ST:qc_prevalence} Prevalence under each repeatability criterion, by study site --------------------------
prev <- read_out("05_qc_sensitivity", "prevalence_by_sample_and_site.csv")
if (!is.null(prev)) {
  smp <- intersect(names(sample_labels), unique(prev$sample))
  tab <- prev %>% mutate(cell = n_cell(cases, n), col = paste(sample, group, sep = "__"),
                         indicator = definition_labels[indicator]) %>%
    select(indicator, col, cell) %>% tidyr::pivot_wider(names_from = col, values_from = cell)
  cols <- unlist(lapply(smp, function(sm) paste(sm, sites_order, sep = "__")))
  tab <- tab[, c("indicator", cols)]
  Ns <- sapply(cols, function(cl) { p <- strsplit(cl, "__")[[1]]; prev$n[prev$sample == p[1] & prev$group == p[2]][1] })
  t2[[length(t2) + 1]] <- list(
    plain_ft(tab, c("Case definition", hdr_N(sub(".*__", "", cols), Ns))) %>%
      span_header(c(" " = 1, setNames(rep(length(sites_order), length(smp)), sample_labels[smp]))),
    "Table {ST:qc_prevalence} Prevalence of airflow obstruction and restrictive spirometric pattern under the 250 mL and ATS/ERS 150 mL repeatability criteria, by study site, n (%).",
    paste("LLN from the GLI-Global equations.", note_small))
}

# ---- Tables {ST:qc_models_binary} and {ST:qc_models_continuous} Associations under each repeatability criterion ------------------------------
mq <- read_out("05_qc_sensitivity", "models_by_sample.csv")
if (!is.null(mq)) {
  t2[[length(t2) + 1]] <- list(models_long(mq, "sample", sample_labels, primary_outcomes),
    "Table {ST:qc_models_binary} Multivariable associations of each predictor with airflow obstruction and restrictive spirometric pattern under the 250 mL and ATS/ERS 150 mL repeatability criteria.",
    note_models, w_models_k(2))
  t2[[length(t2) + 1]] <- list(models_long(mq, "sample", sample_labels, c("fev1", "fvc", "fev1_fvc")),
    "Table {ST:qc_models_continuous} Multivariable associations of each predictor with FEV₁, FVC and FEV₁/FVC under the 250 mL and ATS/ERS 150 mL repeatability criteria.",
    note_models, w_models_k(2))
}

# ---- Table {ST:prev_definition_equation} Prevalence by case definition and reference equation, by study site ----
pe <- read_out("06_reference_equations", "prevalence_by_definition_equation_site.csv")
if (!is.null(pe)) {
  pe <- pe %>% mutate(
    eq = ifelse(indicator == "obstruction_fixed", "Fixed ratio", sub(".*_(NHANES3_AA|GLI2012_AA|GLI2012_Other|GLI_Global)$", "\\1", indicator)),
    def = sub("_(NHANES3_AA|GLI2012_AA|GLI2012_Other|GLI_Global)$", "", indicator))
  def_order <- c("obstruction_fixed", "obstruction_lln", "low_fvc_pct80", "low_fvc_lln_any", "low_fvc_lln_preserved")
  tab <- pe %>% mutate(cell = n_cell(cases, n)) %>%
    select(def, eq, group, cell) %>% tidyr::pivot_wider(names_from = group, values_from = cell) %>%
    arrange(match(def, def_order), match(eq, c("Fixed ratio", names(equation_labels)))) %>%
    mutate(def = definition_labels[def], eq = ifelse(eq == "Fixed ratio", "Fixed ratio", equation_labels[eq])) %>%
    select(def, eq, all_of(sites_order))
  Ns <- pe$n[match(sites_order, pe$group)]
  t2[[length(t2) + 1]] <- list(
    plain_ft(tab, c("Case definition", "Reference equation", hdr_N(sites_order, Ns))) %>%
      merge_v(j = 1) %>% valign(j = 1, valign = "top", part = "body"),
    "Table {ST:prev_definition_equation} Prevalence of airflow obstruction and restrictive spirometric pattern by case definition and reference equation, by study site, n (%).",
    paste("ATS/ERS 150 mL repeatability criterion (main analysis sample).", note_small))

  # ---- Table {ST:reclassification} Participants who change category relative to GLI-Global -------------
  rc <- read_out("06_reference_equations", "reclassification_between_equations.csv")
  if (!is.null(rc)) {
    rc_def <- c(obstruction_lln = definition_labels[["obstruction_lln"]], low_fvc_lln_preserved = definition_labels[["low_fvc_lln_preserved"]],
                low_fvc_lln_any = definition_labels[["low_fvc_lln_any"]], low_fvc_pct80 = definition_labels[["low_fvc_pct80"]])
    rc_eq <- c("GLI_Global (a) vs NHANES3_AA (b)" = "NHANES III (African American)", "GLI_Global (a) vs GLI2012_AA (b)" = "GLI-2012 (African American)")
    tab <- rc %>% filter(outcome %in% names(rc_def), comparison %in% names(rc_eq)) %>%
      mutate(o = match(outcome, names(rc_def)), definition = rc_def[outcome], equation = rc_eq[comparison],
             both_yes = n_cell(both_1, n), glg_only = n_cell(a1_b0, n), other_only = n_cell(a0_b1, n),
             changed = n_cell(a1_b0 + a0_b1, n), kappa = sprintf("%.2f", kappa)) %>%
      arrange(o, equation) %>% select(definition, equation, both_yes, glg_only, other_only, changed, kappa)
    t2[[length(t2) + 1]] <- list(
      plain_ft(tab, c("Case definition", "Comparison equation", "Present under both", "GLI-Global only",
                      "Comparison equation only", "Changed category", "Cohen's kappa")) %>%
        merge_v(j = 1) %>% valign(j = 1, valign = "top", part = "body"),
      paste0("Table {ST:reclassification} Participants who change category between GLI-Global and each comparison equation, n (%), N=", fmt_n(rc$n[1]), "."),
      paste("ATS/ERS 150 mL repeatability criterion (main analysis sample).", note_small))
  }
}

# ---- Table {ST:equation_models} Associations under each reference equation ---------------------------
me <- read_out("06_reference_equations", "models_by_equation.csv")
if (!is.null(me)) {
  t2[[length(t2) + 1]] <- list(models_long(me, "equation", equation_labels, c("obstruction_lln", "low_fvc_pct80", "low_fvc_lln_preserved")),
    "Table {ST:equation_models} Multivariable associations of each predictor with airflow obstruction and restrictive spirometric pattern under each reference equation.",
    paste("ATS/ERS 150 mL repeatability criterion (main analysis sample).", note_models), w_models_k(3))
}


# ---- Multimorbidity (from script 08) --------------------------------------------
# WHO definition: coexistence of two or more chronic conditions in the same individual,
# so airflow obstruction or restrictive spirometric pattern with at least one clinical
# condition is multimorbidity. Five clinical conditions (prior TB, diabetes, CVD,
# hypertension, CKD), available-case: all participants of the main analysis sample,
# each condition among those with it known. HIV is reported in the note (tested only
# at the South African sites). Patterns are shown in the UpSet plot of script 12.
mac <- read_out("08_site_exposures", "multimorbidity_available_case_by_outcome.csv")
if (!is.null(mac)) {
  cols <- paste(rep(primary_outcomes, each = 2), c("Yes", "No"), sep = "__")
  mac <- mac %>% mutate(col = paste(outcome, status, sep = "__"))
  Ng <- mac %>% filter(row == "At least one clinical condition")
  Ng <- setNames(Ng$N, Ng$col)[cols]
  n_main <- nrow(readRDS(file.path(local_dir, "analysis_cohort_150.rds")))
  check_equal(c(sum(Ng[1:2]), sum(Ng[3:4])), c(n_main, n_main), "Multimorbidity: every participant of the main analysis sample")
  # At least one clinical condition: Yes (any condition reported as Yes), Unknown (no Yes and at
  # least one condition don't know, declined, no information or blank), No (all five reported No)
  any_yes <- mac %>% filter(row == "At least one clinical condition") %>% select(col, n_yes = n, N)
  unk <- mac %>% filter(row == "Not classifiable") %>% select(col, n_unk = n)
  lev <- any_yes %>% left_join(unk, by = "col") %>% mutate(n_no = N - n_yes - n_unk)
  lev_row <- function(lab, v) data.frame(row = lab, as.list(setNames(
    sapply(cols, function(cc) { x <- lev[lev$col == cc, ]; n_cell(x[[v]], x$N) }), cols)), check.names = FALSE)
  cond_order <- c("Prior TB", "Diabetes", "CVD", "Hypertension", "CKD")
  cond <- mac %>% filter(row %in% cond_order) %>% mutate(cell = nN_cell(n, N)) %>%
    select(row, col, cell) %>% tidyr::pivot_wider(names_from = col, values_from = cell) %>%
    arrange(match(row, cond_order)) %>% select(row, all_of(cols)) %>% mutate(row = paste0("   ", row))
  blank_row <- function(lab) data.frame(row = lab, as.list(setNames(rep("", 4), cols)), check.names = FALSE)
  tab <- bind_rows(blank_row("At least one clinical condition"),
                   lev_row("   Yes", "n_yes"), lev_row("   No", "n_no"), lev_row("   Unknown", "n_unk"),
                   blank_row("Clinical condition"), cond)
  t2[[length(t2) + 1]] <- list(
    plain_ft(tab, c("", hdr_N(rep(c("Yes", "No"), 2), Ng))) %>%
      span_header(c(" " = 1, "Airflow obstruction" = 2, "Restrictive spirometric pattern" = 2)) %>%
      bold(i = c(1, 5), j = 1, part = "body"),
    paste0("Table {ST:multimorbidity} Multimorbidity among participants with and without airflow obstruction ",
           "and restrictive spirometric pattern, N=", fmt_n(n_main), "."),
    paste0("Data are n (%), or n/N (%) where N is the number with that condition known. ",
           "Multimorbidity was defined as \"the coexistence of two or more chronic conditions in the same individual\" (WHO). ",
           "\"At least one clinical condition\" means airflow obstruction or restrictive spirometric pattern with any of ",
           "prior TB, diabetes, CVD, hypertension or CKD. ",
           "\"Unknown\" denotes participants with no condition reported as Yes and at least one recorded as don't know, ",
           "declined, no information or blank. ",
           "HIV was excluded because testing was not offered in Burkina Faso. Counts below 5 are shown as <5."),
    c(2.6))
}

if (length(t2)) all_tabs <- c(all_tabs, t2) else
  cat("  Outputs of scripts 02, 05 and 06 not found; part 2 skipped\n")

# =============================================================================
# PART 3: the 14 sensitivity analyses (7 case definitions x 2 QC rules), from
# script 06. Case definitions are rows; groups are columns.
# =============================================================================
grid_eqs <- c(GLI_Global = "GLI-Global", NHANES3_AA = "NHANES III African American",
              GLI2012_AA = "GLI-2012 African American")
grid_family <- data.frame(
  stem = c("Airflow obstruction; FEV\u2081/FVC <LLN", "Restrictive spirometric pattern; FVC <80% predicted with FEV\u2081/FVC \u22650.70",
           "Restrictive spirometric pattern; FVC <LLN regardless of FEV\u2081/FVC", "Restrictive spirometric pattern; FVC <LLN with FEV\u2081/FVC \u2265LLN"),
  prev_col = c("copd_lln", "restriction_pct80", "fvc_lln", "fvc_lln_preserved"),
  model_outcome = c("obstruction_lln", "low_fvc_pct80", "low_fvc_lln_any", "low_fvc_lln_preserved"))
grid_defs <- bind_rows(
  data.frame(label = "Airflow obstruction; FEV\u2081/FVC <0.70", prev_col = "copd_fixed", prev_eq = "NHANES3_AA",
             model_outcome = "obstruction_fixed", model_eq = "Not equation-dependent"),
  bind_rows(lapply(seq_len(nrow(grid_family)), function(i) data.frame(
    label = paste0(grid_family$stem[i], " (", grid_eqs, ")"), prev_col = grid_family$prev_col[i],
    prev_eq = names(grid_eqs), model_outcome = grid_family$model_outcome[i], model_eq = names(grid_eqs)))))
qc_labels <- c("Existing QC (250 mL)" = "250 mL repeatability criterion", "ATS/ERS 150 mL" = "ATS/ERS 150 mL repeatability criterion")
gp <- read_out("06_reference_equations", "grid_prevalence_by_qc_rule_and_equation.csv")
gm <- read_out("06_reference_equations", "grid_models_by_qc_rule_and_equation.csv")
t3 <- list()
if (!is.null(gp)) {
  tab <- bind_rows(lapply(seq_len(nrow(grid_defs)), function(i) {
    cells <- unlist(lapply(names(qc_labels), function(q) {
      x <- gp %>% filter(qc_rule == q, equation == grid_defs$prev_eq[i])
      setNames(n_cell(x[[grid_defs$prev_col[i]]], x$N)[match(sites_order, x$site)], paste(q, sites_order, sep = "__"))
    }))
    data.frame(definition = grid_defs$label[i], as.list(cells), check.names = FALSE)
  }))
  Ns <- unlist(lapply(names(qc_labels), function(q) {
    x <- gp %>% filter(qc_rule == q, equation == "NHANES3_AA"); x$N[match(sites_order, x$site)] }))
  t3[[length(t3) + 1]] <- list(
    plain_ft(tab, c("Case definition", hdr_N(rep(sites_order, 2), Ns))) %>%
      span_header(c(" " = 1, setNames(rep(length(sites_order), 2), qc_labels))),
    "Table {ST:grid_prevalence} Prevalence of airflow obstruction and restrictive spirometric pattern under each case definition, reference equation and repeatability criterion, by study site, n (%).",
    paste("Airflow obstruction by FEV₁/FVC <0.70 does not depend on the reference equation.", note_small), c(2.4))
}
if (!is.null(gm)) {
  gm2 <- bind_rows(lapply(seq_len(nrow(grid_defs)), function(i) {
    gm %>% filter(equation == grid_defs$model_eq[i], outcome == grid_defs$model_outcome[i]) %>%
      mutate(outcome = paste0("def", i))
  }))
  for (part in list(list(1:5, "Table {ST:grid_models_obstruction}", "airflow obstruction"), list(6:nrow(grid_defs), "Table {ST:grid_models_restriction}", "restrictive spirometric pattern"))) {
    keys <- paste0("def", part[[1]])
    lab_map <- setNames(grid_defs$label[part[[1]]], keys)
    definition_labels <- c(definition_labels, lab_map)
    t3[[length(t3) + 1]] <- list(models_long(gm2, "qc_rule", qc_labels, keys),
      paste(part[[2]], "Multivariable associations of each predictor with", part[[3]],
            "under each case definition, reference equation and repeatability criterion."),
      note_models, w_models_k(2))
  }
}
rp <- read_out("06_reference_equations", "effect_size_pairs_250_vs_150.csv")
rt <- read_out("06_reference_equations", "effect_size_replication_250_vs_150.csv")
if (!is.null(rp) && !is.null(rt)) {
  rep_order <- bind_rows(
    data.frame(outcome = c("fev1", "fvc", "fev1_fvc", "obstruction_fixed"), equation = "Not equation-dependent"),
    expand.grid(equation = names(grid_eqs),
                outcome = c("obstruction_lln", "low_fvc_pct80", "low_fvc_lln_any", "low_fvc_lln_preserved"),
                stringsAsFactors = FALSE)[, c("outcome", "equation")])
  rep_order$label <- ifelse(rep_order$equation == "Not equation-dependent",
                            definition_labels[rep_order$outcome],
                            paste0(definition_labels[rep_order$outcome], " (", grid_eqs[rep_order$equation], ")"))
  rep_order$key <- paste(rep_order$outcome, rep_order$equation)
  fmt_pair <- function(est, lo, hi, type, outcome) ifelse(type == "logistic",
    sprintf("OR %.2f (95%% CI: %.2f-%.2f)", est, lo, hi),
    ifelse(outcome == "fev1_fvc", sprintf("β %.4f (95%% CI: %.4f, %.4f)", est, lo, hi),
                                  sprintf("β %.3f (95%% CI: %.3f, %.3f)", est, lo, hi)))
  # Intermediate results: paired effect sizes, one block per outcome
  pairs_tab <- rp %>% mutate(key = paste(outcome, equation)) %>% filter(key %in% rep_order$key) %>%
    mutate(o = match(key, rep_order$key), term_o = match(term, term_order),
           outcome_label = rep_order$label[o], term = term_label(term),
           e250 = fmt_pair(estimate_250, ci_low_250, ci_high_250, type, outcome),
           e150 = fmt_pair(estimate_150, ci_low_150, ci_high_150, type, outcome)) %>%
    arrange(o, term_o) %>% select(outcome_label, term, e250, e150)
  t3[[length(t3) + 1]] <- list(
    plain_ft(pairs_tab, c("Outcome", "Predictor", "250 mL repeatability criterion (N=1,619)", "ATS/ERS 150 mL repeatability criterion (N=1,060)")) %>%
      merge_v(j = 1) %>% valign(j = 1, valign = "top"),
    "Table {ST:effect_pairs} Effect sizes under the 250 mL and ATS/ERS 150 mL repeatability criteria, by outcome.",
    paste("Each row is one term from the multivariable models; covariates and study site are from the base model",
          "(age, height, sex, smoking status, SES quintile and study site), and each exposure from the base model plus that exposure.",
          "These paired effect sizes are the data for the replication regressions in Table {ST:effect_replication}."),
    c(2.6, 2.0))
  # Final results: replication slopes, one row per outcome
  rt2 <- rt %>% mutate(key = paste(outcome, equation), o = match(key, rep_order$key)) %>% filter(!is.na(o)) %>% arrange(o)
  slope_tab <- data.frame(outcome = rep_order$label[rt2$o], n = fmt_n(rt2$n_estimates),
    slope = sprintf("%.2f (95%% CI: %.2f-%.2f)", rt2$slope, rt2$ci_low, rt2$ci_high), p = fmt_p(rt2$p_slope_vs_1),
    p0 = fmt_p(rt2$p_slope_gt_0),
    slope_r = sprintf("%.2f (95%% CI: %.2f-%.2f)", rt2$slope_reverse, rt2$ci_low_reverse, rt2$ci_high_reverse),
    p_r = fmt_p(rt2$p_slope_vs_1_reverse), p0_r = fmt_p(rt2$p_slope_gt_0_reverse), r2 = sprintf("%.2f", rt2$r_squared))
  t3[[length(t3) + 1]] <- list(
    plain_ft(slope_tab, c("Outcome", "Number of effect sizes", "Slope, 250 mL on 150 mL", "P (slope = 1)", "P (slope > 0)",
                          "Slope, 150 mL on 250 mL", "P (slope = 1)", "P (slope > 0)", "R²")),
    "Table {ST:effect_replication} Replication of effect sizes between the 250 mL and ATS/ERS 150 mL repeatability criteria, by outcome.",
    paste("For each outcome separately, the effect sizes in Table {ST:effect_pairs} under the 250 mL repeatability criterion (N=1,619) were regressed on",
          "those under the ATS/ERS 150 mL criterion (N=1,060) with the intercept constrained to zero, and in the reverse direction;",
          "P (slope = 1) is a two-sided Student's t-test of the regression coefficient against 1 (15 degrees of freedom);",
          "P (slope > 0) is a one-sided test that the slope is greater than zero. Odds ratios were analysed as log odds ratios. Noise in the predictor attenuates",
          "the slope towards zero (regression dilution), so the two directions bound the true ratio. Height is expressed per 10 cm",
          "in every model, so no single term dominates through its unit. The 1,060 participants are a subset of the 1,619,",
          "so the two sets of effect sizes are not independent and the test is approximate. R² is from the regression through",
          "the origin, calculated around zero, and is identical in both directions."),
    c(2.6))
}
all_tabs <- c(all_tabs, t3)

# ---- Write the supplementary tables in files of consecutive numbers (supp_files in 00_config.R)
tab_num <- sapply(all_tabs, function(x) as.integer(sub("^Table S([0-9]+) .*", "\\1", supp_fill(x[[2]]))))
expected_here <- setdiff(supp_tab, supp_tab[["selection_bias"]])   # the selection-bias table is built by script 11
missing_here <- setdiff(expected_here, tab_num)
if (length(missing_here) > 0) stop("Supplementary tables not built: S", paste(sort(missing_here), collapse = ", S"), call. = FALSE)
check_equal(length(tab_num), length(expected_here), "Supplementary tables built by script 10")
for (stem in names(supp_files)) {
  nums <- intersect(supp_files[[stem]], tab_num)
  sel <- all_tabs[match(sort(nums), tab_num)]
  write_tables(sel, paste0(stem, "_S", min(nums), "_S", max(nums)))
}

# =============================================================================
# Part 4. Calibration of the reference equations in the healthy subset (Z1-Z3)
# =============================================================================
hz <- read_out("06_reference_equations", "healthy_subset_zscores_by_equation_and_site.csv")
hn <- read_out("06_reference_equations", "healthy_subset_size_by_site.csv")
if (!is.null(hz) && !is.null(hn)) {
  eq_lab <- c(NHANES3_AA = "NHANES III (African American)", GLI2012_AA = "GLI-2012 (African American)",
              GLI2012_Other = "GLI-2012 (Other)", GLI_Global = "GLI-Global (race-neutral)")
  meas_lab <- c("FEV1" = "FEV₁", "FVC" = "FVC", "FEV1/FVC" = "FEV₁/FVC")
  qc_z <- c("Existing QC (250 mL)" = "250 mL repeatability criterion",
            "ATS/ERS 150 mL" = "ATS/ERS 150 mL repeatability criterion")
  crit <- c(N_cohort = "Analytical sample", never_smoked = "Never-smoked",
            no_respiratory_symptoms = "No respiratory symptoms",
            no_respiratory_diagnosis_or_inhaler = "No respiratory diagnosis or inhaler use",
            no_tb = "No prior or current TB", no_cardiac_disease = "No cardiac disease",
            no_acute_infection = "No acute infection at screening",
            N_healthy = "Healthy subset (all criteria)")
  note_def <- paste("Healthy subset: never-smoked; no persistent cough, phlegm, wheeze or shortness of breath;",
    "no doctor-diagnosed asthma, chronic bronchitis, emphysema or COPD and no inhaled respiratory medication;",
    "no prior or current TB; no cardiac disease (heart attack, angina, heart failure or current cardiovascular disease);",
    "no acute infection at screening. Each criterion had to be recorded as No; Yes, don't know or missing excluded",
    "the participant. Criteria follow Hankinson et al. 1999 (NHANES III), Smith et al. 2020 and Banze, Calderwood et al. 2025.",
    "Hypertension, diabetes, chronic kidney disease, HIV and solid fuel exposure were not exclusion criteria.",
    "Participants were not selected on spirometry.", note_small)
  note_z <- paste("Cells show mean z-score (SD), then n below the lower limit of normal (LLN, z < −1.645)/N (%).",
    "For a calibrated equation, mean z is about 0, SD about 1 and about 5% fall below the LLN.",
    "A negative mean z means the equation over-predicts. All healthy participants are included in every cell",
    "(no outliers removed).", note_small)

  t4 <- list()
  # Z1: size of the healthy subset by criterion
  z1 <- bind_rows(lapply(names(qc_z), function(q) {
    x <- hn[hn$qc_rule == q, ]; x <- x[match(sites_order, x$site), ]
    out <- data.frame(qc = qc_z[[q]], criterion = unname(crit))
    for (k in seq_len(nrow(x))) {
      N <- x$N_cohort[k]
      out[[x$site[k]]] <- vapply(names(crit), function(v)
        if (v == "N_cohort") fmt_n(N) else nN_cell(x[[v]][k], N), "")
    }
    bmi <- ifelse(x$N_healthy < small_n, "—", sprintf("%.1f (%.1f)", x$bmi_mean_healthy, x$bmi_sd_healthy))
    rbind(out, setNames(data.frame(qc_z[[q]], "BMI (kg/m²) in healthy subset, mean (SD)", t(bmi)), names(out)))
  }))
  t4[[1]] <- list(plain_ft(z1, c("Repeatability criterion", "Criterion", sites_order)) %>% merge_v(j = 1) %>%
                    valign(j = 1, valign = "top") %>% align(j = 1:2, align = "left", part = "all"),
    "Table Z1 Size of the healthy subset by criterion, study site and repeatability criterion, n/N (%).",
    note_def, c(1.4, 2.6))
  # Z2, Z3: mean z (SD) and n below the LLN, by equation, measure and site
  for (k in seq_along(qc_z)) {
    q <- names(qc_z)[k]
    x <- hz[hz$qc_rule == q, ]
    rows <- expand.grid(e = names(eq_lab), m = names(meas_lab), stringsAsFactors = FALSE)
    cols <- sites_order
    tab <- data.frame(measure = unname(meas_lab[rows$m]), equation = unname(eq_lab[rows$e]))
    for (s in cols) tab[[s]] <- vapply(seq_len(nrow(rows)), function(i) {
      r <- x[x$equation == rows$e[i] & x$measure == rows$m[i] & x$site == s, ]
      if (!nrow(r) || r$N < small_n) return("Not estimated (n<5)")
      sprintf("%.2f (%.2f)\n%s", r$z_mean, r$z_sd, nN_cell(r$below_lln_n, r$N))
    }, "")
    Nh <- hn$N_healthy[hn$qc_rule == q][match(cols, hn$site[hn$qc_rule == q])]
    t4[[length(t4) + 1]] <- list(
      plain_ft(tab, c("Measure", "Equation", hdr_N(cols, Nh))) %>% merge_v(j = 1) %>%
        valign(j = 1, valign = "top") %>% align(j = 1:2, align = "left", part = "all") %>% hline(i = c(4, 8), border = officer::fp_border(width = 0.5), part = "body"),
      paste0("Table Z", k + 1, " Calibration of three reference equations in the healthy subset, ", qc_z[[q]],
             ": mean z-score (SD) and n below the LLN/N (%), by study site."),
      note_z, c(0.9, 2.1))
  }
  write_tables(t4, "AWIGen_healthy_subset_zscores")
}

cat(">>> 10 done\n")
