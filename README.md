# SIS affiliation and maternal-perinatal health service use in Peru (ENDES 2016–2022) — analysis code

Analysis code for the manuscript:

> Soto-Becerra P, Urrunaga-Pastor D, Castillo A, Espinola-Sánchez M, Segundo Paredes J,
> Vera-Loyola E, Jumpa Santamaría M, Maguiña JL, Ugarte Ubilluz O. *Comprehensive Health
> Insurance (SIS) affiliation and the use of maternal-perinatal health services in Peru: an
> analysis of the Demographic and Family Health Survey (ENDES) 2016–2022.* Manuscript in preparation.

The study estimates the effect of affiliation to Peru's Comprehensive Health Insurance
(*Seguro Integral de Salud*, SIS) — compared with having no health insurance — on antenatal care
(at least 1, 4 and 6 visits; number of visits), childbirth care (skilled attendance, facility
delivery) and postnatal care (within 2, 7 and 30 days) among women whose last child was 12 months
old or younger. It uses inverse probability of treatment weighting (IPTW) targeting the average
treatment effect on the treated (ATT), combined with the ENDES complex survey design, and reports
marginal risks, risk ratios and risk differences for 2016–2019 and 2020–2022.

**The journal version of the manuscript is not available yet because the manuscript is being
prepared for submission. A link to the preprint will be added here when it is posted.**

## Usage

You can either download a zip file containing the directory, or you can clone it by using

```
git clone https://github.com/psotob91/sis-maternal-health-services-peru
```

In either case, you can then use the `dhs_peru_impct_insur_maternal.Rproj` file to open an
RStudio session in the directory you have just downloaded. After placing the ENDES microdata as
described under [Data](#data), you may render the Quarto files in the order given under
[Order of execution](#order-of-execution), or run them chunk by chunk.

## Status

The scripts in this repository are published **exactly as they were run for the 2024 version of
the manuscript, without modification** (see `CHECKSUMS.sha256`; verify with
`sha256sum -c CHECKSUMS.sha256`). A full computational replication and code review are in
progress; corrections, if any, will be released as new tagged versions of this repository rather
than by editing the files in place.

## Repository contents

| Path | Content |
|---|---|
| `Source/process_data_*.R` | One function per ENDES module (REC0111, REC21, REC41, REC42, RE516171, RECH0, RECH1, RECH4, REC91): reads the `.SAV` file of a given year, selects variables and writes a tidy `.rds`. `process_data_rec91.R` is not called by the pipeline. |
| `0_Import_Data.qmd` | Runs the module functions for 2016–2022, merges the modules, builds exposure, outcomes, covariates and pooled survey weights; writes `Data/Tidy/datos_final*.rds` (pooled, 2016–2019, 2020–2022). |
| `1_analisis.qmd` | Descriptive analysis: SIS coverage by year, Table 1 and crude outcomes, pooled and by period (`Tables/Tabla1*.docx`, `Tables/Tabla_outcomes_crudos*.docx`). |
| `2_analisis_inf_causal.qmd` | Main analysis, pooled 2016–2022: propensity score (WeightIt, logistic model, ATT, stabilised), common support and covariate balance (cobalt), survey-weighted outcome models (survey) and marginal effects (marginaleffects). Writes `Tables/Tabla_Efectos.docx` and `Figures/*.png`. |
| `2_analisis_inf_causal_periodo2016_2019.qmd`, `2_analisis_inf_causal_periodo2020_2022.qmd` | Same analysis by period (reported in the manuscript). They differ from the pooled script only in the input file and output names. |
| `2_analisis_inf_causal_sensibilidad.qmd` | Sensitivity analysis: doubly robust estimation (IPTW plus outcome regression), wealth quintiles instead of splines. Writes `Tables/Tabla_Efectos_Sensitivity_Doble_Robusto.docx`. |
| `Tables/`, `Figures/` | Output tables and figures produced by the scripts above. `Tables/Tablas_Editadas.docx` is a manually edited (translated) compilation of the output tables, not produced by code. `Figures/plot_cobertura.png` and `Figures/plot_outcomes.png` were saved interactively. |
| `Codebook_Pool_DHS_Peru.xlsx` | Variable codebook used to build the pooled dataset. |
| `R/extract_results.R`, `results/` | Added in 2026: transcribes the cells of `Tables/*.docx` to CSV so the Quarto manuscript reads numbers programmatically. It does not re-run any analysis. |

### Order of execution

```
Source/*.R  ->  0_Import_Data.qmd  ->  1_analisis.qmd  ->  2_analisis_inf_causal*.qmd
```

Paths are built with `here::here()` relative to the project root
(`dhs_peru_impct_insur_maternal.Rproj`). The original run was on Windows; some file names are
referenced with different letter case than on disk, which matters on case-sensitive file systems.

## Data

The analysis uses the public microdata of the *Encuesta Demográfica y de Salud Familiar* (ENDES)
2016–2022, published by the Instituto Nacional de Estadística e Informática (INEI) of Peru at
<https://proyectos.inei.gob.pe/microdatos/>. Microdata are **not** redistributed here. To run
the code, download the ENDES modules listed above for each year and place the `.SAV` files in
`Data/Raw/<year>/`.

## Software

R 4.3.2 (Windows 10 x64) with Quarto. Packages (loaded through `pacman::p_load`): tidyverse,
here, rio, janitor, labelled, furrr, survey, srvyr, WeightIt, cobalt, rms, splines,
marginaleffects, sandwich, gt, gtsummary, flextable, summarytools, Hmisc, tictoc. Versions
recorded in the 2024 rendered reports include WeightIt 0.14.2, cobalt 4.5.2, marginaleffects
0.16.0, gtsummary 1.7.2 and dplyr 1.1.3. A locked environment will accompany the replication
release.

## Contributions

| Name | Affiliation | Role |
|---|---|---|
| [Percy Soto-Becerra](https://github.com/psotob91) | Universidad Privada del Norte, Lima, Peru | Author/maintainer and creator of R code |

## Licence

Code: MIT. Tables and figures: CC BY 4.0. ENDES microdata: terms of use of INEI.
