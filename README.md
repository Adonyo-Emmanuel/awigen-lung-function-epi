# AWI-Gen lung function epidemiology

Analysis code for the manuscript

> Lung function variability and the burden of pre-bronchodilator airflow obstruction and restrictive spirometric pattern in South Africa and Burkina Faso: results from the AWI-Gen study

submitted to *BMJ Open Respiratory Research*.

The code reproduces the analyses, Supplementary Tables S1–S26 and Figures 1–3 and Supplementary Figures S1–S2 of the manuscript.

## Data

This repository contains code only. AWI-Gen data contain personal and clinical information and are not publicly available. Researchers can apply for access through the data access procedure established by the AWI-Gen study. No participant-level data, outputs or intermediate files are stored here, and `.gitignore` excludes the `inputs/` and `bmj_revision_outputs/` folders and common data file types.

## Analyses

- **Main analysis.** Participants with repeatable spirometry under the ATS/ERS 2019 150 mL repeatability criterion (N = 1,060), with predicted values and lower limits of normal (LLN) from the race-neutral GLI-Global equations.
  - Airflow obstruction is pre-bronchodilator FEV1/FVC < LLN.
  - Restrictive spirometric pattern is FEV1/FVC ≥ LLN with FVC < LLN.
- **Sensitivity analyses.**
  - A 250 mL repeatability criterion (N = 1,619).
  - The fixed ratio FEV1/FVC < 0.70, FVC < 80% predicted and FVC < LLN regardless of FEV1/FVC.
  - The NHANES III and GLI-2012 African American reference equations.

These settings are defined once, in `R/00_config.R`.

## Requirements

R with the following packages:

- `data.table`, `dplyr`, `tidyr`, `broom`
- `rspiro` (0.5 or later, for GLI-Global)
- `gtsummary` (2.0 or later), `flextable`, `officer` (tables)
- `ggplot2`, `forestploter`, `sf`, `rnaturalearth` (figures); `ragg` is optional, for TIFF output

The scripts do not install packages; a missing package stops the run with an error.

## Input files

Place the following AWI-Gen files in a folder named `inputs/` in the repository root (or one level above it).

| File | Content | Used by |
|---|---|---|
| `lung_function_data_cleaned.csv` | Analytical sample of the original submission | 01 |
| `lung_function_data.csv` | The same sample with raw response codes | 01 |
| `spirometry_hiv_phase2.csv` | HIV status, AWI-Gen wave 2 | 01 |
| `awigen_spirometry_repeatable_fev1_repeatable_fvc_NHANES3_AMR.tsv` | Spirometry quality-control output | 01 |
| `awigen_spirometry_pre_blows_with_REDCap_data.tsv` | Pre-bronchodilator manoeuvres | 01, 04 |
| `awigen_spirometry_post_blows_with_REDCap_data.tsv` | Post-bronchodilator manoeuvres | 07 |
| `spirometry_redcap_data.csv` | Pre-spirometry screening | 09 |
| `ses_data_phase2.csv` | Household asset score, all wave 2 participants | 01 |
| `awigen2_main_data.csv` | Study site of every wave 2 participant | 01 |
| `spirometry_phase1_data.csv` | AWI-Gen wave 1 characteristics | 11 |

## How to run

From the repository root:

```bash
mkdir -p bmj_revision_outputs
for i in 01 02 03 04 05 06 07 08 09 10 11 12; do
  Rscript R/${i}_*.R > bmj_revision_outputs/log_${i}.txt 2>&1 || { echo "Script ${i} failed, see log_${i}.txt"; break; }
  echo "${i} done"
done
```

Each script writes its results to its own subfolder of `bmj_revision_outputs/` and a log to `bmj_revision_outputs/log_<number>.txt`. Script 01 stops if the analytical sample of the original submission is not reproduced exactly.

## Scripts

| Script | Purpose |
|---|---|
| `00_config.R` | Paths, analysis settings and shared functions, sourced by every script |
| `01_build_analysis_cohort.R` | Rebuilds and checks the analytical sample; derives HIV status, within-site SES quintiles and predictor coding; adds the repeatability flags and case definitions |
| `02_predictor_coding_audit.R` | Recorded response codes of every predictor, by site |
| `03_main_models_corrected_hiv.R` | Univariable and multivariable linear and logistic regression models |
| `04_spirometry_qc_audit.R` | Manoeuvre-level quality control, acceptability and quality grades by site |
| `05_qc_sensitivity_analyses.R` | Main (150 mL) and sensitivity (250 mL) analysis samples; prevalence and associations under each |
| `06_reference_equation_comparison.R` | GLI-Global, NHANES III and GLI-2012 African American equations; alternative case definitions; reclassification |
| `07_bronchodilator_subset.R` | Bronchodilator responsiveness testing |
| `08_site_exposures_and_multimorbidity.R` | Exposures by site, prior TB and site differences, multimorbidity |
| `09_spirometry_screening_by_site.R` | Pre-spirometry screening and spirometry completion by site |
| `10_publication_tables.R` | Supplementary Tables S1–S4 and S6–S26, as Word files |
| `11_selection_bias_table.R` | Supplementary Table S5, wave 1 characteristics across selection stages |
| `12_figures.R` | Figures 1–3 and Supplementary Figures S1–S2, as PDF and 600 dpi TIFF files |

## Citation

Please cite the manuscript above if you use this code. The citation will be updated on publication.

## Licence

MIT, see `LICENSE`.
