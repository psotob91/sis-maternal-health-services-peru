# SIS affiliation and use of maternal and perinatal health services in Peru (ENDES 2016–2022)

This repository contains the R code and the aggregate results of the study:

> Soto-Becerra P, Urrunaga-Pastor D, Castillo A, Espinola-Sánchez M, Segundo Paredes J,
> Vera-Loyola E, Jumpa Santamaría M, Maguiña JL, Ugarte Ubilluz O. *Comprehensive Health
> Insurance (SIS) affiliation and use of maternal and perinatal health services in Peru: a
> propensity score-weighted analysis of cross-sectional national survey data, 2016–2022.*

The study estimates the effect of affiliation to Peru's Comprehensive Health Insurance (*Seguro Integral de
Salud*, SIS), compared with having no health insurance, on antenatal, childbirth and postnatal care among women
whose last child was 12 months old or younger. It uses inverse probability weighting within the complex survey
design of the Demographic and Family Health Survey (ENDES), for the periods 2016–2019 and 2020–2022.

## Contents

| Path | Content |
|---|---|
| `_targets.R`, `analysis/pipeline.R` | Pipeline: which step depends on what |
| `analysis/R/` | Analysis scripts, described in [`analysis/README.md`](analysis/README.md) |
| `analysis/data_manifest.csv` | SHA-256 checksums of the 56 survey files used |
| `analysis/check_results.R` | Compares regenerated results with the published ones |
| `results/` | Aggregate results; `results/manuscript/` has the tables and figures of the article |
| `renv.lock` | Versions of R and of every package |

## Reproduce the analysis

1. **Software.** Install R 4.6.0 and clone this repository. Open R in its folder; `renv` starts by itself. Then run
   `renv::restore()`, which installs the recorded package versions in a library of this project only. On Windows,
   packages that are no longer distributed as binaries need [Rtools](https://cran.r-project.org/bin/windows/Rtools/).
   The figures use the Arial font.
2. **Data.** Download the ENDES modules REC0111, REC21, REC41, REC42, RE516171, RECH1, RECH23 and REC94 for each year
   from 2016 to 2022 from the INEI portal (<https://proyectos.inei.gob.pe/microdatos/>), in SPSS format, and place them
   in `Data/Raw/<year>/<MODULE>.sav`. To use another folder, or the ZIP files of the portal without extracting them, copy
   `analysis/paths.example.yaml` to `analysis/paths.local.yaml` and edit it.
3. **Run.** `targets::tar_make()` runs the whole analysis from the survey files (about two hours on a laptop, one step at a time).
4. **Check.** `Rscript analysis/check_results.R` compares every number in the regenerated CSV files with the published
   version.

`targets` records the code, data, package versions and outputs of each step. A second `tar_make()` runs only the steps
affected by a change, and `targets::tar_outdated()` lists them. Intermediate files, such as the multiple imputations,
are never reused when something they depend on has changed. The survey files are compared with the checksums before
anything runs; if INEI has replaced a file, the pipeline stops and names it (set the environment variable
`ENDES_ALLOW_CHANGED=1` to continue). The random seed is fixed in `analysis/R/00_setup.R`.

## Data

The survey microdata are public but are not included here: download them from INEI (step 2). Files with individual
records are never versioned; this repository contains only code and aggregate results.

## How to cite

Cite the article and this code; `CITATION.cff` gives the reference (on GitHub, "Cite this repository").

## Contributions

| Name | Affiliation | Role |
|---|---|---|
| [Percy Soto-Becerra](https://github.com/psotob91) | Universidad Privada del Norte, Lima, Peru | Author/maintainer and creator of R code |

## Licence

Code: MIT (`LICENSE`). Tables, figures and aggregate results: CC BY 4.0 (`LICENSE-CC-BY-4.0.md`). ENDES data are
subject to the terms of use of INEI. Comments in the code are in Spanish.
