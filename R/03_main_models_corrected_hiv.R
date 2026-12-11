# =============================================================================
# 03_main_models_corrected_hiv.R
# Univariable and multivariable models (Tables S3 to S10, Figures 2 and 3) with the
# corrected HIV status, corrected SES and corrected predictor coding from script 01.
# Primary analysis: ATS/ERS 150 mL sample (N = 1,060), airflow obstruction
# (FEV1/FVC < LLN) and restrictive spirometric pattern (FVC < LLN with FEV1/FVC >= LLN) under
# GLI-Global; the same models in the 250 mL sample (N = 1,619) are the sensitivity
# analysis. The published TB, diabetes and hypertension estimates (fixed ratio and
# FVC < 80% predicted, NHANES III, N = 1,619) are reproduced as a check.
#
# Reviewer comment: AE-03
# Inputs : 00_local_data/analysis_cohort.rds
# Outputs: 03_main_models/*.csv
# =============================================================================

source("R/00_config.R")
cat("\n>>> 03 MAIN MODELS WITH CORRECTED HIV STATUS\n")

cohort <- readRDS(file.path(local_dir, "analysis_cohort.rds"))
samples <- list("150 mL (main)" = cohort %>% filter(qc_150ml), "250 mL (sensitivity)" = cohort)
md <- prepare_model_data(samples[["150 mL (main)"]])

outcomes <- c(fev1 = "linear", fvc = "linear", fev1_fvc = "linear",
              airflow_obstruction = "logistic", lung_restriction = "logistic")
predictors <- c("age", "height", "sex", "tobacco_use", "ses_quintile", "gene_site", exposures)

fit <- function(outcome, terms, type, data = md) {
  terms[terms == "height"] <- "height_dm"   # height per 10 cm in every model
  f <- as.formula(paste(outcome, "~", paste(terms, collapse = " + ")))
  if (type == "logistic") glm(f, data = data, family = binomial()) else lm(f, data = data)
}
label_terms <- function(df) {
  df %>% mutate(term = ifelse(startsWith(term, "gene_site"),
                              paste0("Site ", site_name(sub("gene_site", "", term)), " (vs Soweto)"), term))
}

# ---- Univariable models (Tables S3 to S5) -------------------------------------
uni <- bind_rows(lapply(names(samples), function(sm) {
  dd <- prepare_model_data(samples[[sm]])
  bind_rows(lapply(names(outcomes), function(o) {
    bind_rows(lapply(predictors, function(p) {
      tidy_fit(fit(o, p, outcomes[[o]], data = dd), outcomes[[o]]) %>%
        filter(term != "(Intercept)") %>% mutate(outcome = o, predictor = p)
    }))
  })) %>% mutate(sample = sm)
})) %>%
  label_terms() %>%
  mutate(estimate_ci = format_estimate(estimate, ci_low, ci_high, outcomes[outcome]),
         p_value = signif(p_value, 3)) %>%
  select(sample, outcome, predictor, term, n_model, estimate, ci_low, ci_high, estimate_ci, p_value)
write_out(uni, "03_main_models", "univariable_models.csv")

# ---- Multivariable models (Tables S6 to S10, Figures 2 and 3) -----------------
base_terms <- base_covariates
models <- c(list("Base model" = base_terms),
            setNames(lapply(exposures, function(x) c(base_terms, x)), paste("Base model +", exposures)))
all_terms <- bind_rows(lapply(names(samples), function(sm) {
  dd <- prepare_model_data(samples[[sm]])
  bind_rows(lapply(names(outcomes), function(o) {
    bind_rows(lapply(names(models), function(m) {
      tidy_fit(fit(o, models[[m]], outcomes[[o]], data = dd), outcomes[[o]]) %>%
        filter(term != "(Intercept)") %>% mutate(outcome = o, model = m)
    }))
  })) %>% mutate(sample = sm)
})) %>%
  label_terms() %>%
  mutate(estimate_ci = format_estimate(estimate, ci_low, ci_high, outcomes[outcome]),
         p_value = signif(p_value, 3)) %>%
  select(sample, outcome, model, term, n_model, estimate, ci_low, ci_high, estimate_ci, p_value)
write_out(all_terms, "03_main_models", "multivariable_all_terms.csv")

expo_rows <- all_terms %>%
  filter(model != "Base model", mapply(function(t, m) startsWith(t, sub("Base model \\+ ", "", m)), term, model))
write_out(expo_rows, "03_main_models", "multivariable_exposure_estimates.csv")

# HIV estimates: primary analysis
hiv_rows <- bind_rows(
  uni %>% filter(sample == "150 mL (main)", predictor == "hiv_status") %>% mutate(analysis = "Univariable") %>% select(-predictor),
  expo_rows %>% filter(sample == "150 mL (main)", model == "Base model + hiv_status") %>% mutate(analysis = "Multivariable") %>% select(-model)
) %>% select(analysis, everything())
print(hiv_rows %>% select(analysis, outcome, n_model, estimate_ci, p_value))
hiv_rows <- hiv_rows %>% select(-sample)
write_out(hiv_rows, "03_main_models", "hiv_estimates_corrected.csv")

# ---- HIV: estimates by ascertainment population (editor comment 3) --------------
# A: all participants with known HIV status (includes Nanoro self-reported positives)
# B: South African sites only, where voluntary testing was offered (protocol)
# C: Soweto only, where most testing took place
# (primary analysis sample and outcomes)
hiv_pops <- list(
  "A All sites with known status" = prepare_model_data(samples[["150 mL (main)"]], restrict_hiv = FALSE),
  "B South African sites" = md %>% filter(as.character(gene_site) %in% south_african_sites),
  "C Soweto only" = md %>% filter(as.character(gene_site) == "6"))
outcome_types <- outcomes
hiv_pop_rows <- bind_rows(lapply(names(hiv_pops), function(pn) {
  dd <- hiv_pops[[pn]] %>% filter(!is.na(hiv_status))
  terms <- c(base_terms, "hiv_status")
  if (n_distinct(dd$gene_site) < 2) terms <- setdiff(terms, "gene_site")
  bind_rows(lapply(names(outcome_types), function(o) {
    tp <- outcome_types[[o]]
    tidy_fit(fit(o, terms, tp, data = dd), tp) %>%
      filter(term == "hiv_status1") %>%
      transmute(population = pn, outcome = o, n_model,
                n_positive = sum(dd$hiv_status == 1), n_negative = sum(dd$hiv_status == 0),
                estimate_ci = format_estimate(estimate, ci_low, ci_high, tp),
                p_value = signif(p_value, 3))
  }))
}))
print(hiv_pop_rows)
write_out(hiv_pop_rows, "03_main_models", "hiv_estimates_by_population.csv")
hiv_site_counts <- md %>% filter(!is.na(hiv_status)) %>% count(site = site_name(gene_site), hiv_status)
write_out(hiv_site_counts, "03_main_models", "hiv_positive_negative_by_site_in_models.csv")

# ---- Reproduction of published non-HIV estimates (submitted Results) ----------
published <- data.frame(
  outcome = c("obstruction_fixed", "obstruction_fixed", "low_fvc_pct80"),
  term = c("tb1", "diabetes1", "hypertension1"),
  published = c("OR 2.86 (95% CI: 1.75-4.59)", "OR 0.50 (95% CI: 0.24-0.94)", "OR 1.46 (95% CI: 1.07-2.00)"))
# Submitted coding (SES_tertiles, as published) on the submitted sample, to show the
# pipeline reproduces the published estimates; corrected coding beside it
sub <- readRDS(file.path(local_dir, "submitted_sample_1619.rds"))
for (v in names(valid_rules)) if (paste0(v, "_submitted") %in% names(sub)) sub[[v]] <- sub[[paste0(v, "_submitted")]]
md_sub <- prepare_model_data(sub)
repro_sub <- bind_rows(lapply(seq_len(nrow(published)), function(i) {
  x <- sub("1$", "", published$term[i])
  tidy_fit(fit(published$outcome[i], c(base_terms, x), "logistic", data = md_sub), "logistic") %>%
    filter(term == published$term[i]) %>%
    transmute(outcome = published$outcome[i], term, n_submitted_coding = n_model,
              reproduced_submitted_coding = format_estimate(estimate, ci_low, ci_high, "logistic"))
}))
# Corrected coding, same published definitions and sample (N = 1,619)
md_250 <- prepare_model_data(cohort)
repro_cor <- bind_rows(lapply(seq_len(nrow(published)), function(i) {
  x <- sub("1$", "", published$term[i])
  tidy_fit(fit(published$outcome[i], c(base_terms, x), "logistic", data = md_250), "logistic") %>%
    filter(term == published$term[i]) %>%
    transmute(outcome = published$outcome[i], term, n_corrected_coding = n_model,
              corrected_coding = format_estimate(estimate, ci_low, ci_high, "logistic"))
}))
repro <- published %>% left_join(repro_sub, by = c("outcome", "term")) %>%
  left_join(repro_cor, by = c("outcome", "term"))
print(repro)
write_out(repro, "03_main_models", "reproduction_of_published_estimates.csv")
cat(">>> 03 done\n")
