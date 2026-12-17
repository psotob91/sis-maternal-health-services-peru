# Codebook

Variables and result files of the analysis. The variable names of the survey are those of the ENDES files, in SPSS format.
The complete methods are in Additional file 2 of the article.

## Survey files and how they are joined

| File | Content | Variables used | Joined by |
|---|---|---|---|
| REC0111 | Woman's basic data | v005, v008, v012, v015, v021, v022, v024, v025, v106, v131, v190, v191 | Year and `caseid` |
| REC41 | Pregnancy, delivery and postnatal care | midx, m2a–m2c, m2n, m3a–m3c, m14, m15, m66–m68, m70–m72 | Base: one record per birth |
| RE516171 | Marriage and work | v502, v731 | Year and `caseid` |
| REC42 | Health insurance | v481, v481d–v481h, v481x | Year and `caseid` |
| REC21 | Birth history | bidx, bord, b0, b3, b4, b5 | Year, `caseid` and birth index (midx = bidx) |
| RECH23 | Household characteristics | shregion (natural region) | Year and household (`caseid` without its last three characters) |
| REC94 | Maternity, questions of Peru | idx94, s413 | Year, `caseid` and birth index (idx94 = midx) |
| RECH1 | Household members | hvidx, qh25a (nationality, from 2018) | Year, household and line number |

`caseid` identifies a woman only within a year: the surveys are cross-sectional, and the same code in two years is not the
same woman.

## Study population

The last live birth (midx = 1) of women with a complete interview (v015 = 1), aged 15 years or older, whose mother tongue is
not foreign, with 12 months or less between the birth and the interview (v008 − b3, children alive or dead), who
reported only SIS or no insurance, and with complete covariates except those that are imputed. The number of women after
each step is in `results/flow.csv`.

## Exposure

| Value | Definition |
|---|---|
| SIS only (1) | v481 = 1 and v481g = 1, with no other insurance (v481d, v481e, v481f, v481h and v481x = 0) |
| Uninsured (0) | v481 = 0 and no insurance of any type |
| Excluded | Any other insurance, alone or with SIS, or missing data |

It is measured at the interview. Affiliation during the pregnancy (s413) is used in a sensitivity analysis.

## Outcomes

| `outcome` | Definition |
|---|---|
| `anc_num` | Number of antenatal visits (m14), with any provider; 0 if there was no antenatal care; "don't know" is missing |
| `anc1`, `anc4`, `anc6` | At least 1, 4 and 6 antenatal visits |
| `parto` | Skilled birth attendance: physician, *obstetra* (professional midwife) or nurse (m3a–m3c) |
| `fac` | Delivery in a health facility (m15), public or private, including a private doctor's office (code 32) |
| `facsk` | Institutional delivery: in a health facility and with skilled personnel (definition of INEI) |
| `pn2`, `pn7`, `pn30` | Check of the newborn (m70) by a physician, *obstetra* or nurse (m72) within 2, 7 and 30 days of the birth (m71) |

All are 1 (yes) or 0 (no), except `anc_num`. Variants for the sensitivity analyses: antenatal visits with at least one by
skilled personnel (m2a–m2c), and check of the mother instead of the newborn (m66–m68).

## Covariates of the propensity score

| Covariate | Source | Coding in the model |
|---|---|---|
| Age | v012 | Years; restricted cubic spline with five knots |
| Department | v024 | 25 categories |
| Area of residence | v025 | Urban, rural |
| Natural region | shregion | Metropolitan Lima, rest of the coast, highlands, Amazon; with its interaction with area. Only in the main model (M2) |
| Education | v106 | No education or pre-school, primary, secondary, higher |
| Employment | v731 | Working (1–3) or not (0); imputed if missing |
| Mother tongue | v131 | Spanish, Quechua, Aymara or other native language; imputed if missing. The codes of 2016 differ from those of 2017–2022 |
| Wealth | v191 | Weighted percentile within the survey year; restricted cubic spline with five knots |
| Marital status | v502 | Currently, formerly, never married or cohabiting |
| Birth order | bord | 1, 2–3, 4 or more |
| Survey year | — | Categorical |
| Type of birth | b0 | Single, multiple |
| Child's sex | b4 | Female, male |

Employment and mother tongue were not asked in the reduced questionnaire used in part of 2020 and 2021 (1,035 women of the
study). They are imputed five times (`mice`, 15 iterations).

## Weights and survey design

| Element | Definition |
|---|---|
| Survey weight | v005 / 10⁶. To join the years, the weights of each year are multiplied by a population value and divided by their sum |
| Population values | 8,310,107 (2016–2017), 8,476,682 (2018–2019) and 9,436,445 (2020–2022), from the projections of INEI published in 2009 ([tables 3.18 and 3.21](https://proyectos.inei.gob.pe/web/biblioineipub/bancopub/est/lib0846/libro.pdf)). They are approximate; weights with the population of each year are a sensitivity analysis (`W1` in `design_weights_sens.csv`) |
| Primary sampling unit | Year and cluster (v021) |
| Strata | Year and department × area in 2016–2017; year and v022 in 2018–2022 |
| Weight of the analysis | Survey weight × 1 (SIS) or e/(1 − e) (uninsured), where e is the propensity score. Not truncated |

## Names used in the result files

**Models.** `m2` or M2 is the main model, used in the main analysis. `m1` or M1 is the model without natural region, a sensitivity analysis. `macro` is the natural
region.

**Columns**

| Column | Meaning |
|---|---|
| `mu1`, `mu0` | Proportion (mean for `anc_num`) among SIS-affiliated women: observed, and expected had they been uninsured |
| `rd`, `rr` | Risk difference (difference in means for `anc_num`) and risk ratio |
| `_lo`, `_hi` | Limits of the 95% confidence interval |
| `se_mest` | Standard error by M-estimation, which accounts for the estimated propensity score |
| `se_naive` | Standard error with the propensity score taken as known |
| `df`, `fmi` | Degrees of freedom and fraction of missing information (rules of Rubin) |
| `n`, `n_tratados`, `n_controles`, `n_y` | Women in the analysis, SIS-affiliated, uninsured, and with the outcome observed |
| `ess_controles` | Effective sample size of the uninsured group |
| `smd` | Standardised mean difference |
| `epv` | Events per parameter of the outcome model |
| `rule` | Robustness rule: `R1` robust, `R2` not robust, `R3` positive with a size that depends on the estimator |

Effects are proportions (0.085 is 8.5 percentage points) in the files of `results/`, and percentage points in most files of
`results/manuscript/`.

**Values in Spanish**

| Value | Meaning |
|---|---|
| `M2 (principal)`, `IPW (principal)` | Main analysis; weighting estimator |
| `Mantenido` | Outcome as defined above |
| `C7/C8` | Variants of the outcomes: antenatal care with skilled personnel; check of the mother |
| `C4b: consultorio privado no institucional` | Private doctor's office not counted as a health facility |
| `Sens. C2a: riqueza v191 reescalado` | Wealth as the rescaled score, not the percentile |
| `Sens. C2c: riqueza quintil v190` | Wealth as the quintile of INEI |
| `Sens. a: excluye cuestionario reducido` | Women with the reduced questionnaire excluded |
| `Sens. b: indicador de faltante` | Missing category instead of imputation |
| `Sens. hijos <= 24 meses` | Births in the last 24 months |
| `AIPW completo`, `AIPW parsimonioso` | Doubly robust estimator with the full or the parsimonious outcome model |
| `+ Firth` | With Firth's bias-reduced outcome model |

## Result files

### Results of the article and sensitivity analyses, in `results/`

| File | Content |
|---|---|
| `flow.csv`, `flow_dead_children_aux.csv` | Births and women after each selection step; women whose child had died |
| `m2_mest.csv` | Main analysis and its sensitivity analyses |
| `m2_rules.csv` | Robustness rules with the main model |
| `m2_design_balance.csv`, `m2_design_summary.csv` | Covariate balance of the three specifications evaluated for the main model |
| `m2_prognostic_smd.csv`, `prognostic_balance_m2.csv` | Balance of the prognostic score after weighting |
| `m1_mest.csv`, `m1_mest_per_imputation.csv` | Estimates with the model without natural region, combined and by imputation |
| `m1_estimators.csv`, `m1_rules.csv`, `m1_prognostic_smd.csv`, `m1_macro_balance.csv` | Model without natural region: other estimators, rules, balance of the prognostic score and of the natural region |
| `m1_vs_m2.csv` | Models without natural region and main compared |
| `aipw_full_m2.csv` | Doubly robust estimator with the full outcome model |
| `crude_vs_adjusted_m2.csv` | Unadjusted and weighted differences |
| `period_contrast_m2.csv` | Difference between the effects of the two periods |
| `age24_m2.csv` | Births in the last 24 months |
| `evalues_m2.csv` | E-values, for using and for not using each service |
| `s413_crosstab.csv`, `s413_by_year.csv`, `s413_balance.csv`, `s413_sensitivity.csv` | Affiliation during the pregnancy: description, and analysis with concordant exposure |
| `nationality_place.csv`, `nationality_by_year.csv`, `excl_foreign_sens.csv`, `foreign_tongue_excluded.csv` | Nationality and place of delivery; analysis without non-Peruvian women |
| `design_weights_sens.csv`, `variance_design_summary.csv`, `population_weights.csv` | Other variance designs and population weights |
| `maternal_check_reduced.csv` | Check of the mother among women with the reduced questionnaire |
| `index_births_before_dec2019.csv`, `uninsured_profile_m2.csv` | Births before December 2019; characteristics of the groups |

### Checks, in `results/`

| File | Content |
|---|---|
| `code_tabs.csv`, `var_labels.csv` | Codes, labels and frequencies of each survey variable by year |
| `v191_scale_by_year.csv`, `shregion_coverage.csv`, `region_macro_crosstab.csv` | Scale of the wealth score; natural region by year and by department |
| `na_by_year_last_birth.csv`, `m1_imputation_check.csv` | Missing values by year; observed and imputed distributions |
| `m2_validation.csv`, `validation_mest_m1.csv`, `validation_mest_m1_glm_weightit.csv` | Checks of the estimation code |
| `sessioninfo_*.txt` | Versions of R and of the packages used in each step |

### Figures and formatted tables, in `results/manuscript/`

| File | Content |
|---|---|
| `table1_m2.csv`, `table1_m2_long.csv` | Table 1, as published and in long format |
| `effects_m2_mest.csv` | Main effects with their labels |
| `tableS1_outcomes_m2.csv`, `flow_m2.csv`, `balance_smd_m2_imp1.csv`, `numbers_m2.csv` | Outcomes by group, selection flow, balance, and numbers cited in the text |
| `tableS*_m2.csv` | Formatted versions of the files of `results/` |
| `fig1_*`, `fig2_*`, `fig3_*`, `figS_*` | Figures (PDF, PNG and TIFF); those with a period in the name are the separate panels, in PNG |
| `figdata_*_m2.csv` | Curves of the supplementary figures |

The numbers of the `tableS*` files are not those of the article; the README gives the file of each table.
