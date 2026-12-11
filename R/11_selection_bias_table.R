# =============================================================================
# 11_selection_bias_table.R
# Selection-bias table (number from supp_tab in 00_config.R): AWI-Gen wave 1 characteristics of four overlapping
# groups, to assess potential selection bias. Rebuilds the table of the submitted
# manuscript with the main analysis sample (ATS/ERS 150 mL criterion, N = 1,060)
# in place of the 250 mL sample (N = 1,619).
#   (i)   AWI-Gen 1: four-site wave 1 participants with tobacco smoking data
#   (ii)  AWI-Gen 2: those in (i) with wave 2 data
#   (iii) Completed RHQ: those in (ii) who completed the RHQ at wave 2
#   (iv)  Repeatable spirometry: main analysis sample with wave 1 and wave 2 data
# All characteristics are measured at wave 1; within-site SES quintiles are derived in (i).
#
# Reviewer comment: R1 (selection and representativeness)
# Inputs : spirometry_phase1_data.csv (wave 1), awigen2_main_data.csv (wave 2),
#          00_local_data/analysis_cohort.rds (from script 01)
# Outputs: 11_selection_bias/selection_bias_group_counts.csv
#          10_publication_tables/AWIGen_supplementary_table_S5_<date>.docx (with the other tables)
# Requires gtsummary (>= 2.0), flextable and officer
# =============================================================================

source("R/00_config.R")
suppressPackageStartupMessages({
  library(gtsummary)
  library(flextable)
  library(officer)
})
cat("\n>>> 11 SELECTION BIAS TABLE\n")
theme_gtsummary_compact(font_size = 8)
table_font <- "Calibri"
set_flextable_defaults(font.family = table_font)

excluded_site_labels <- c("3", "5", "NAIROBI", "NAVRONGO")
is_excluded_site <- function(x) toupper(trimws(as.character(x))) %in% excluded_site_labels

# ---- (i) AWI-Gen 1 ------------------------------------------------------------
w1_raw <- read_any(files$wave1)
w1_sites <- w1_raw %>%
  filter(!is_excluded_site(site)) %>%
  mutate(study_id = std_id(study_id))
check_equal(nrow(w1_sites), 8013, "Four-site AWI-Gen 1 participants")

w1 <- w1_sites %>%
  filter(!is.na(tobacco_use_qc), tobacco_use_qc != -999) %>%
  # Within-site SES quintiles of the wave 1 asset score, with group (i) at each site as the
  # reference population; same method as the models (site_quintile(), 00_config.R)
  mutate(ses_c_qc = suppressWarnings(as.numeric(ses_c_qc)),
         ses_c_qc = ifelse(ses_c_qc %in% c(-999, -8, -555), NA, ses_c_qc),
         ses_quintile = site_quintile(ses_c_qc, site))
if (any(w1$ses_c_qc < 0, na.rm = TRUE)) stop("ses_c_qc contains negative values; check the codebook before continuing")
cat("  Wave 1 SES quintile sizes by site:\n"); print(table(w1$site, w1$ses_quintile, useNA = "ifany"))
check_equal(nrow(w1), 8004, "AWI-Gen 1 with tobacco smoking data")

# ---- (ii) AWI-Gen 2 -----------------------------------------------------------
w2_raw <- read_any(files$wave2_main) %>% mutate(study_id = std_id(study_id))
w2_sites <- w2_raw %>% filter(study_id %in% w1_sites$study_id)
check_equal(n_distinct(w2_sites$study_id), 4828, "Four-site AWI-Gen 2 participants")
w2_ids <- unique(w2_sites$study_id[w2_sites$study_id %in% w1$study_id])
check_equal(length(w2_ids), 4825, "AWI-Gen 2 with AWI-Gen 1 smoking data")

# ---- (iii) Completed RHQ ------------------------------------------------------
rhq_sites <- w2_sites %>% filter(a_respiratory_health_complete == 2)
check_equal(n_distinct(rhq_sites$study_id), 3498, "Four-site completed RHQ")
rhq_ids <- unique(rhq_sites$study_id[rhq_sites$study_id %in% w1$study_id])
check_equal(length(rhq_ids), 3496, "Completed RHQ with AWI-Gen 1 smoking data")

# ---- (iv) Main analytical sample (ATS/ERS 150 mL criterion) --------------------
main150 <- readRDS(file.path(local_dir, "analysis_cohort.rds")) %>%
  filter(qc_150ml) %>%
  mutate(study_id = std_id(study_id))
check_equal(nrow(main150), 1060, "Main analytical sample (ATS/ERS 150 mL)")

main_not_w1 <- setdiff(main150$study_id, w1$study_id)
main_not_w2 <- setdiff(intersect(main150$study_id, w1$study_id), w2_ids)
main_ids <- intersect(intersect(main150$study_id, w1$study_id), w2_ids)
cat("  Main sample without AWI-Gen 1 smoking data:", length(main_not_w1), "\n")
cat("  Main sample with AWI-Gen 1 data but not in AWI-Gen 2:", length(main_not_w2), "\n")
cat("  Main sample in the comparison:", length(main_ids), "\n")

counts <- tibble(
  group = c("AWI-Gen 1", "AWI-Gen 2", "Completed RHQ", "Repeatable spirometry (ATS/ERS 150 mL)"),
  n = c(nrow(w1), length(w2_ids), length(rhq_ids), length(main_ids))
)
write_out(counts, "11_selection_bias", "selection_bias_group_counts.csv")

# ---- Table ------------------------------------------------------------------------
prep <- function(ids = NULL) {
  d <- if (is.null(ids)) w1 else w1 %>% filter(study_id %in% ids)
  d %>% transmute(
    age = age_c,
    female = sex == 0,
    height = round(standing_height_qc / 1000, 2),
    weight = weight_qc,
    ever_smoking = tobacco_use_qc == 1,
    ses = factor(ses_quintile, levels = 1:5,
                 labels = c("1 (lowest)", "2", "3", "4", "5 (highest)"))
  )
}

one_table <- function(d, header) {
  tbl_summary(
    d,
    type = list(c(female, ever_smoking) ~ "dichotomous"),
    value = list(female ~ TRUE, ever_smoking ~ TRUE),
    label = list(age ~ "Age (years)", female ~ "Sex (Female)", height ~ "Height (m)",
                 weight ~ "Weight (kg)", ever_smoking ~ "Ever-smoking", ses ~ "SES quintile"),
    statistic = list(all_continuous() ~ "{median} ({p25}, {p75})",
                     all_categorical() ~ "{n} ({p}%)"),
    digits = list(age ~ 0, height ~ 2, weight ~ 0, all_categorical() ~ c(0, 1)),
    missing = "ifany", missing_text = "Missing"
  ) %>%
    modify_header(stat_0 = paste0("**", header, "**  \nN = {style_number(N)}")) %>%
    modify_footnote(everything() ~ NA)
}

s1 <- tbl_merge(
  list(one_table(prep(), "AWI-Gen 1"),
       one_table(prep(w2_ids), "AWI-Gen 2"),
       one_table(prep(rhq_ids), "Completed RHQ"),
       one_table(prep(main_ids), "Repeatable spirometry")),
  tab_spanner = FALSE
)

n_out <- 1060 - length(main_ids)
note <- paste0(
  "Data are n (%) or median (25th, 75th percentile). RHQ, respiratory health questionnaire; ",
  "SES, socioeconomic status. All characteristics were measured at AWI-Gen wave 1. ",
  "SES quintiles were derived within each site from the wave 1 asset score of all participants in the first column. ",
  "Each later column includes only participants with AWI-Gen wave 1 data who were also present ",
  "in the corresponding later study group. The table assesses potential selection bias and does ",
  "not describe selection of the main analysis sample. The repeatable-spirometry column includes ",
  format(length(main_ids), big.mark = ","), " of the 1,060 participants in the main analysis ",
  "(ATS/ERS 150 mL repeatability criterion)",
  if (n_out == 0) "." else paste0("; ", n_out, if (n_out == 1) " participant lacked" else " participants lacked",
                                  " AWI-Gen wave 1 smoking data or AWI-Gen 2 data.")
)
title <- "Table {ST:selection_bias} AWI-Gen wave 1 characteristics of participants at successive stages of selection into the main analysis sample."

ft <- as_flex_table(s1) %>%
  font(fontname = table_font, part = "all") %>%
  fontsize(size = 8, part = "all") %>%
  padding(padding.top = 1, padding.bottom = 1, part = "all") %>%
  autofit()

title <- supp_fill(title)

doc <- read_docx() %>%
  body_add_fpar(fpar(ftext(title, fp_text(bold = TRUE, font.size = 10, font.family = table_font)))) %>%
  body_add_flextable(ft) %>%
  body_add_fpar(fpar(ftext(note, fp_text(font.size = 8, font.family = table_font))))
f <- out_path("10_publication_tables", paste0("AWIGen_supplementary_table_S", supp_tab[["selection_bias"]], "_",
                                             format(Sys.Date(), "%Y%m%d"), ".docx"))
print(doc, target = f)
cat("  wrote", f, "\n")
cat("<<< 11 done\n")
