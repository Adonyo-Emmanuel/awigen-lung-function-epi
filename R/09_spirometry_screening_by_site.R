# =============================================================================
# 09_spirometry_screening_by_site.R
# Tabulates the pre-spirometry health screening (REDCap form "Spirometry
# eligibility", rspe_* items) and spirometry completion by site, so that the
# Methods list the screening items actually used and the number of participants
# not tested.
#
# Reviewer comments: R1-04 (participant selection), Methods accuracy for the
#   contraindication list, R2-04 (number of blows and valid blows recorded)
# Codes are reported as stored; label them from the REDCap codebook.
#
# Inputs : spirometry_redcap_data.csv (raw REDCap export with gene_site)
# Outputs: 09_screening/*.csv
# =============================================================================

source("R/00_config.R")
cat("\n>>> 09 SPIROMETRY SCREENING BY SITE\n")

rc <- read_any(files$redcap_spiro) %>%
  mutate(study_id = std_id(study_id), gene_site = as.character(gene_site)) %>%
  filter(gene_site %in% analysis_sites) %>%
  distinct(study_id, .keep_all = TRUE) %>%
  mutate(site = site_name(gene_site))
cat("  REDCap records at the four analysis sites:", nrow(rc), "\n")

value_counts <- function(data, vars) {
  bind_rows(lapply(vars, function(v) {
    data %>% mutate(code = ifelse(is.na(.data[[v]]), "NA", as.character(.data[[v]]))) %>%
      count(site, code) %>% mutate(variable = v)
  })) %>% select(variable, site, code, n) %>% arrange(variable, site, code)
}

form_vars <- intersect(c("a_respiratory_health_complete", "b_spirometry_eligibility_complete",
                         "c_spirometry_test_complete", "d_reversibility_test_complete"), names(rc))
write_out(value_counts(rc, form_vars), "09_screening", "form_completion_by_site.csv")

screened <- if ("b_spirometry_eligibility_complete" %in% names(rc)) {
  rc %>% filter(b_spirometry_eligibility_complete == 2)
} else rc
cat("  Participants with a completed eligibility form:", nrow(screened), "\n")

rspe_vars <- grep("^rspe_", names(screened), value = TRUE)
rspe_vars <- setdiff(rspe_vars, c("rspe_participation_note", "rspe_researcher_question"))
write_out(value_counts(screened, rspe_vars), "09_screening", "screening_items_by_site.csv")

spiro_vars <- intersect(c("spiro_pass", "spiro_num_of_blows", "spiro_num_of_vblows",
                          "rspir_salb_admin", "rspir_num_of_blows", "rspir_num_of_vblows"), names(rc))
write_out(value_counts(rc, spiro_vars), "09_screening", "spirometry_blows_by_site.csv")
cat(">>> 09 done\n")
