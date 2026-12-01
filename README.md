# SIS affiliation and use of maternal and perinatal health services in Peru (ENDES 2016–2022)

This repository contains the R code used in the study:

> Soto-Becerra P, Urrunaga-Pastor D, Castillo A, Espinola-Sánchez M, Segundo Paredes J,
> Vera-Loyola E, Jumpa Santamaría M, Maguiña JL, Ugarte Ubilluz O. *Comprehensive Health
> Insurance (SIS) affiliation and use of maternal and perinatal health services in Peru: a
> propensity score-weighted analysis of cross-sectional national survey data, 2016–2022.*

The study estimates the effect of affiliation to Peru's Comprehensive Health Insurance
(*Seguro Integral de Salud*, SIS), compared with having no health insurance, on antenatal,
childbirth and postnatal care among women whose last child was 12 months old or younger. It uses
inverse probability of treatment weighting within the complex survey design of the Demographic
and Family Health Survey (ENDES), for the periods 2016–2019 and 2020–2022.

**The journal version of the manuscript is not available yet because the manuscript is being
prepared for submission. A link to the preprint will be added here when it is posted.**

## Usage

You can either download a zip file containing the directory, or you can clone it by using

```
git clone https://github.com/psotob91/sis-maternal-health-services-peru
```

In either case, you can then use the `dhs_peru_impct_insur_maternal.Rproj` file to open an
RStudio session in the directory you have just downloaded. After downloading the data (see
below), render the Quarto files in this order, or run them line by line:

1. `0_Import_Data.qmd`: data cleaning and construction of the analysis datasets.
2. `1_analisis.qmd`: descriptive tables.
3. `2_analisis_inf_causal_periodo2016_2019.qmd` and `2_analisis_inf_causal_periodo2020_2022.qmd`:
   main analysis by period, as reported in the manuscript.
4. `2_analisis_inf_causal.qmd` (all years combined) and `2_analisis_inf_causal_sensibilidad.qmd`
   (sensitivity analysis).

The functions in `Source/` read each ENDES module and are called from `0_Import_Data.qmd`.
Tables and figures are saved in `Tables/` and `Figures/`. The script `R/extract_results.R` copies
the values of the output tables to CSV files in `results/`, which are used to write the manuscript.

## Versions

- **Version 1.0.0** (tag `v1.0.0`): the scripts above, exactly as run in 2024 (see `CHECKSUMS.sha256`).
- **Version 2.0.0** (tag `v2.0.0`): the reanalysis reported in the manuscript, in `analysis_v2/`, with
  aggregate results in `results_v2/`. It reproduces the 2024 results exactly before applying corrections
  to the data handling (numeric codes instead of value labels, harmonised wealth index, parity), multiple
  imputation for the reduced telephone questionnaire of 2020–2021, and M-estimation of the variance that
  accounts for the estimated propensity score and the survey design. See `analysis_v2/README.md`.

The 2024 scripts are kept unchanged; the reanalysis lives in its own folder.

## Data

The study uses the public microdata of the ENDES 2016–2022, available from the Instituto Nacional
de Estadística e Informática (INEI) of Peru at <https://proyectos.inei.gob.pe/microdatos/>. The
data are not included in this repository. Download the modules REC0111, REC21, REC41, REC42,
RE516171, RECH0, RECH1 and RECH4 for each year and place the `.SAV` files in `Data/Raw/<year>/`.

## Software

Version 1.0.0: R 4.3.2 with Quarto. Main packages: survey, WeightIt, cobalt, marginaleffects, tidyverse,
gtsummary and flextable. Version 2.0.0: R 4.6 with the packages pinned in `analysis_v2/renv.lock`.

## Contributions

| Name | Affiliation | Role |
|---|---|---|
| [Percy Soto-Becerra](https://github.com/psotob91) | Universidad Privada del Norte, Lima, Peru | Author/maintainer and creator of R code |

## Licence

MIT. Tables and figures are licensed under CC BY 4.0. ENDES data are subject to the terms of use
of INEI.
