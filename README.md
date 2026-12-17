# SIS affiliation and use of maternal and perinatal health services in Peru (ENDES 2016–2022)

[![Code licence: MIT](https://img.shields.io/badge/code-MIT-blue.svg)](LICENSE)
[![Results licence: CC BY 4.0](https://img.shields.io/badge/results-CC%20BY%204.0-blue.svg)](LICENSE-CC-BY-4.0.md)

R code, aggregated results and figures of the study:

> Soto-Becerra P, Urrunaga-Pastor D, Castillo A, Espinola-Sánchez M, Segundo Paredes J, Vera-Loyola E, Jumpa
> Santamaría M, Maguiña JL, Ugarte Ubilluz O. *Comprehensive Health Insurance (SIS) affiliation and use of maternal and
> perinatal health services in Peru: a propensity score-weighted analysis of cross-sectional national survey data,
> 2016–2022.* Manuscript, 2026.

With this repository and the public survey files you can obtain every estimate and figure of the article.

## The study at a glance

| | |
|---|---|
| **Question** | Effect of affiliation to the *Seguro Integral de Salud* (SIS), compared with no health insurance, on the use of antenatal, childbirth and newborn postnatal care |
| **Data** | Demographic and Family Health Survey of Peru (ENDES), 2016–2022; cross-sectional, public |
| **Population** | Women aged 15–49 years with a live birth in the 12 months before the interview who reported only SIS or no insurance: 13,413 in 2016–2019 and 9,855 in 2020–2022 |
| **Comparison** | Affiliated only to SIS or without any insurance, at the interview |
| **Outcomes** | Ten: antenatal visits (number; at least 1, 4 and 6), skilled birth attendance, delivery in a health facility, institutional delivery, and newborn check within 2, 7 and 30 days |
| **Estimand** | Average effect in the affiliated (ATT): risk difference and risk ratio, in each period |
| **Method** | Propensity score weights × survey weights; M-estimation variance that follows the survey design; multiple imputation of two covariates in 2020–2022 |
| **Software** | R 4.6.0, with the package versions fixed by `renv` and the steps run by `targets` |
| **Time to reproduce** | About 2 hours |

The methods, their limitations, and the reasons and timing of the analysis decisions are in the article and in its
Additional file 2.

## Contents

| Path | Content |
|---|---|
| `_targets.R`, `analysis/pipeline.R` | Pipeline: which step depends on what |
| `analysis/R/` | Analysis scripts, one per step, and shared functions; described in [`analysis/README.md`](analysis/README.md) |
| `analysis/get_data.R` | Obtains the survey files from INEI and checks them |
| `analysis/data_manifest.csv` | List of the 56 survey files with their addresses and SHA-256 checksums |
| `analysis/check_results.R` | Compares the regenerated results with the published ones, number by number |
| `docs/codebook.md` | Definition of every variable, names used in the files, and content of every result file |
| `results/` | Aggregated results (CSV); `results/manuscript/` has the figures and formatted tables |
| `renv.lock` | Versions of R and of the packages |

In the names of files and steps, `m2` is the propensity score model of the main analysis and `m1` is the model without
natural region, reported as a sensitivity analysis.

## Data

| | |
|---|---|
| **Source** | Instituto Nacional de Estadística e Informática (INEI), Peru: <https://proyectos.inei.gob.pe/microdatos/> |
| **Access** | Public, free and without registration. The survey files are anonymized |
| **In this repository** | No. INEI distributes the microdata; no file with individual records is included here |
| **Files used** | Eight SPSS files per year, 56 in total (360 MB), in 49 zip files of the portal (281 MB) |
| **Exact versions** | [`analysis/data_manifest.csv`](analysis/data_manifest.csv): address, size and SHA-256 of each file |
| **Variables** | [`docs/codebook.md`](docs/codebook.md) |

Step 2 below downloads the files and places them in `Data/Raw/<year>/<FILE>.sav`. In the portal they have these codes:

| Year | 2016 | 2017 | 2018 | 2019 | 2020 | 2021 | 2022 |
|---|---|---|---|---|---|---|---|
| **Survey** | 548 | 605 | 638 | 691 | 739 | 760 | 786 |

| File | RECH1 | RECH23 | REC0111 | REC21 | REC41, REC94 | REC42 | RE516171 |
|---|---|---|---|---|---|---|---|
| **Module, 2016–2019** | 64 | 65 | 66 | 67 | 69 | 70 | 71 |
| **Module, 2020–2022** | 1629 | 1630 | 1631 | 1632 | 1633 | 1634 | 1635 |

If you already have the zip files, add `--zips <folder>` to the command of step 2. To keep the survey files in another
folder, or to use the zip files without extracting them, copy `analysis/paths.example.yaml` to
`analysis/paths.local.yaml` and edit it.

The files are compared with the checksums before anything runs, because INEI sometimes publishes a file again. If one is
different, the script and the pipeline stop and name it. To continue with the new file, set the environment variable
`ENDES_ALLOW_CHANGED=1`.

**File of 2022 published again.** The list has the version of RE516171 of 2022 that the portal had on 17 December 2026.
With the version that INEI distributed before, the estimates are identical: of the variables used here, only the
employment of one woman outside the study population differs.

## Requirements

- **R 4.6.0.** The packages are installed in step 1 with the versions of `renv.lock`. On Windows, a package without a
  binary needs [Rtools](https://cran.r-project.org/bin/windows/Rtools/).
- **Git**, to obtain the repository and to compare the results.
- **Arial font**, for the figures.
- **Computer.** 8 GB of memory and 2 GB of disk are enough.
- **Internet** for steps 1 and 2.

The analysis was run on Windows 10 (4 cores, 32 GB of memory). It has not been tested on Linux or macOS.

## Reproduce the analysis

From the root of the repository, in a terminal:

```
Rscript -e "renv::restore()"           # 1. install the packages, in a library of this project only
Rscript analysis/get_data.R            # 2. obtain the survey files from INEI and check them
Rscript -e "targets::tar_make()"       # 3. run the analysis
Rscript analysis/check_results.R       # 4. compare with the published results
```

| Step of the analysis | Time |
|---|---|
| Main analysis and its sensitivity analyses (`m2_main`) | 50 minutes |
| Multiple imputation for the model without natural region (`m1_imputation`) | 30 minutes |
| Estimators with the model without natural region (`m1_estimators`) | 13 minutes |
| Specification, imputation and balance of the main model (`m2_design`) | 9 minutes |
| The other 12 steps | 12 minutes |
| **Total**, one step at a time | **1 hour 54 minutes** |

**What to expect.** Step 4 ends with `65 of 65 result files match HEAD`. It ignores relative differences under 0.000001.
As a quick check, `results/manuscript/effects_m2_mest.csv` gives these risk differences, in percentage points, for the
main analysis:

| Outcome | `outcome` | 2016–2019: RD (95% CI) | 2020–2022: RD (95% CI) |
|---|---|---|---|
| At least four antenatal visits | `anc4` | 8.54 (6.15 to 10.93) | 7.87 (4.41 to 11.33) |
| Institutional delivery | `facsk` | 2.95 (0.87 to 5.03) | 4.17 (1.04 to 7.31) |
| Newborn check within two days | `pn2` | 3.98 (1.93 to 6.04) | 5.37 (2.09 to 8.65) |

The estimates for childbirth care in 2020–2022 depended on the estimator; the article explains how to read them.

### Random numbers

Only the multiple imputation uses random numbers. The seed is `SEED` in `analysis/R/00_setup.R` (20261130).

### What is stored and when it runs again

`targets` stores the state of each step in `_targets/` (not versioned) and repeats a step only if something it depends on
changes: a survey file, its code, the shared functions, an earlier step, a result file, or the version of R or of a package
that it uses. The imputed data are never reused after such a change. `targets::tar_outdated()` lists the steps that would
run, `targets::tar_visnetwork()` draws them, and `targets::tar_destroy()` deletes what is stored.

## Tables and figures of the article

Files are in `results/`. The step is the name of the target in `_targets.R`; its script is in
[`analysis/README.md`](analysis/README.md).

| Article | File | Step |
|---|---|---|
| Table 1 | `manuscript/table1_m2.csv` | `tables` |
| Figure 1. Selection of the study population | `manuscript/fig1_flow_m2.*` (counts: `flow.csv`) | `flow_diagram` |
| Figure 2. Effects by outcome and period | `manuscript/fig2_effects_forest_m2.*` (data: `manuscript/effects_m2_mest.csv`) | `figures` |
| Figure 3. Estimates with other estimators | `manuscript/fig3_robustness_m2.*` (data: `m2_mest.csv`, `m2_rules.csv`) | `figures` |
| Table S1. Outcomes and missing values | `manuscript/tableS1_outcomes_m2.csv` | `tables` |
| Table S2. Insurance at interview and affiliation during the pregnancy | `s413_crosstab.csv` | `exposure_q413` |
| Table S3. Nationality and place of delivery | `nationality_place.csv` | `nationality` |
| Table S4. Estimated effects, main analysis | `manuscript/effects_m2_mest.csv` | `tables` |
| Table S5. Unadjusted and weighted differences | `crude_vs_adjusted_m2.csv` | `reporting` |
| Table S6. Differences between periods | `period_contrast_m2.csv` | `reporting` |
| Table S7. Sensitivity analyses | `m2_mest.csv`, `m1_mest.csv`, `m2_rules.csv` | `m2_main`, `m1_main` |
| Table S8. Balance of the prognostic score | `prognostic_balance_m2.csv` | `reporting` |
| Table S9. Concordant exposure | `s413_sensitivity.csv` | `exposure_q413` |
| Table S10. Non-Peruvian women excluded | `excl_foreign_sens.csv` | `nationality` |
| Table S11. Variance design and weights | `design_weights_sens.csv`, `variance_design_summary.csv` | `variance_design` |
| Table S12. E-values | `evalues_m2.csv` | `evalues` |
| Figures S1–S3. Propensity scores, balance, distributions | `manuscript/figS_ps_m2.*`, `figS_love_m2.*`, `figS_ecdf_m2.*` | `figures` |
| Table S13. Sample size and response | Not computed: published by INEI (Appendix A of the annual reports) | — |
| Tables S14–S16. Survey files, outcomes and covariates | [`docs/codebook.md`](docs/codebook.md) | — |
| Table S17. Specifications of the propensity score | `m2_design_summary.csv` | `m2_design` |
| Table S18. Settings | `analysis/R/`, [`docs/codebook.md`](docs/codebook.md) | — |

## How the results were checked

- **Complete run.** On 17 December 2026 the analysis was run from the survey files in a new copy of this repository, with
  nothing stored and with the previous version of one survey file ([Data](#data)). The result files matched the ones
  published here, except the frequencies of that file in `code_tabs.csv`, and Figures 1–3 and S1–S3 were identical.
- **Run with the current survey files.** On the same day, the steps that read the survey files were run again with the
  files listed in `analysis/data_manifest.csv`. All the estimates, tables and figures were identical.
- **Download.** The script of step 2 was tested with the files of 2022 from the INEI portal, and with local copies of the
  zip files of the seven years.
- **Estimation code.** With the weights taken as known, the estimates and standard errors were compared with those of the
  `survey` package. With the estimated propensity score, they were compared with those of `WeightIt`, for the childbirth
  outcomes of 2016–2019 with the model without natural region and without strata. The derivatives were compared with numerical ones. The
  differences, all negligible, are in `m2_validation.csv`, `validation_mest_m1.csv` and
  `validation_mest_m1_glm_weightit.csv`, in `results/`.
- **Repeated estimates.** The steps `exposure_q413`, `nationality`, `evalues` and `variance_design` estimate the main
  analysis again and stop if it differs from `m2_mest.csv`.

There are no automatic tests: the checks need the survey files.

## Cite

Please cite the article and this code. The reference of the code is in [`CITATION.cff`](CITATION.cff) ("Cite this repository"
on GitHub). Cite INEI as the source of the ENDES microdata.

## Contributions

| Name | Affiliation | Role |
|---|---|---|
| [Percy Soto-Becerra](https://orcid.org/0000-0001-5332-9254) | Universidad Privada del Norte, Lima, Peru | Author and maintainer of the R code |
| [Augusto Racchumí-Vela](https://orcid.org/0000-0001-7695-1978) | Instituto Nacional de Oftalmología "Dr. Francisco Contreras Campos", Lima, Peru | Co-author of the R code |

The code was written with the assistance of Claude Code (Anthropic), and was reviewed and validated by the authors.

## Questions and errors

If a result cannot be reproduced, [open an issue](https://github.com/psotob91/sis-maternal-health-services-peru/issues) with
the step that failed, the message (the log of each step is in `analysis/logs/`) and the output of `sessionInfo()`.
Maintainer: [Percy Soto-Becerra](https://github.com/psotob91).

## Licence

Code: [MIT](LICENSE). Tables, figures and aggregated results: [CC BY 4.0](LICENSE-CC-BY-4.0.md). The ENDES microdata belong
to INEI and are subject to its conditions. Comments in the code are in Spanish.
