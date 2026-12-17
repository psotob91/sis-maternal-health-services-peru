# Analysis

The estimand is the average treatment effect on the treated (ATT) of being affiliated only to SIS, compared with
having no health insurance. It is estimated by inverse probability weighting with survey weights; the variance comes
from stacked M-estimation that accounts for the estimated propensity score and the complex sampling design (primary
sampling units within strata). See Additional file 2 of the article for the full methods.

## Steps

`targets::tar_make()`, from the repository root, runs them in the right order.

| Target | Script in `R/` | What it does | Main outputs in `results/` |
|---|---|---|---|
| `codes` | `01_tabulate_codes.R` | Numeric codes and value labels of every variable by survey year | `code_tabs.csv`, `var_labels.csv` |
| `data` | `02_build_data.R` | Analysis file (by numeric code) and selection flow | `flow.csv`, `na_by_year_last_birth.csv` |
| `m1_imputation` | `03_imputation_without_region.R` | Multiple imputation for the model without natural region | `m1_imputation_check.csv` |
| `m1_main` | `04_model_without_region.R` | Propensity score model without natural region (M1), reported as a sensitivity analysis; validation of the M-estimation | `m1_mest.csv`, `validation_mest_m1*.csv` |
| `m1_estimators` | `05_estimators_without_region.R` | Doubly robust and entropy balancing estimators with M1; robustness rules; balance of natural region | `m1_estimators.csv`, `m1_rules.csv`, `m1_macro_balance.csv` |
| `m2_design` | `06_propensity_score_specification.R` | Specification of the main model (M2) by covariate balance only; multiple imputation | `m2_design_balance.csv`, `m2_design_summary.csv` |
| `m2_main` | `07_main_analysis.R` | **Main analysis (M2)**, its sensitivity analyses and the robustness rules | `m2_mest.csv`, `m2_rules.csv`, `m2_validation.csv` |
| `tables` | `08_manuscript_tables.R` | Tables and numbers of the article | `manuscript/table*_m2.csv`, `manuscript/numbers_m2.csv` |
| `figure_data` | `09_figure_data.R` | Aggregated curves for the figures | `manuscript/figdata_*_m2.csv` |
| `figures` | `10_figures.R` | Figures 2 and 3 and the supplementary figures | `manuscript/fig2_*`, `fig3_*`, `figS_*_m2.*` |
| `flow_diagram` | `11_flow_diagram.R` | Figure 1 | `manuscript/fig1_flow_m2.*` |
| `exposure_q413` | `12_exposure_question_413.R` | Insurance at interview and affiliation during the pregnancy (question 413) | `s413_*.csv` |
| `nationality` | `13_nationality_place_of_delivery.R` | Nationality and place of delivery by insurance group; exclusion of non-Peruvian women | `nationality_*.csv`, `excl_foreign_sens.csv` |
| `reporting` | `14_reporting_tables.R` | AIPW estimator with the full outcome model, M1 and M2, prognostic balance, unadjusted differences, differences between periods, 24-month window | `aipw_full_m2.csv`, `m1_vs_m2.csv`, `period_contrast_m2.csv`, `age24_m2.csv` and others |
| `evalues` | `15_evalues.R` | E-values for using and for not using each service | `evalues_m2.csv` |
| `variance_design` | `16_variance_design_weights.R` | Alternative variance designs and annual population weights | `design_weights_sens.csv` |

Shared functions: `00_setup.R` (paths, seed, reading of the survey files), `m1_data.R` (analysis sample, survey design
and imputation models), `mest_functions.R` (estimating equations, influence functions, Rubin's rules, E-values) and
`m2_helpers.R` (the main estimator applied to subsamples, alternative designs and the non-use scale). Scripts 12 to 16
check that they reproduce the main estimates before writing their results.

Individual-level files are written to `analysis/data/` and the log of each step to `analysis/logs/`; neither is
versioned.

## Propensity score models

Both models include age, department, area of residence, education, employment, mother tongue, wealth (weighted
percentile within survey year), marital status, survey year, type of birth, birth order and child's sex. The main
model (M2) adds the ENDES natural region and its interaction with area of residence; its specification was chosen by
covariate balance among three candidates (step `m2_design`). The model without them (M1) is reported as a sensitivity
analysis.

Mother tongue and employment were not asked in the reduced questionnaire of 2020–2021 and are multiply imputed (the
analysis uses five imputations; for M1, the first five of 20).
