# analysis_v2

Reanalysis of the effect of SIS-only health insurance (vs. no insurance) on maternal and newborn
care use among women whose most recent child was 12 months old or younger, Peru DHS (ENDES) 2016-2019
and 2020-2022. The estimand is the average treatment effect on the treated (ATT), estimated by inverse
probability weighting with survey weights, and its variance by stacked M-estimation that accounts for
the estimated propensity score and the complex sampling design (PSUs within strata).

## Requirements

- R 4.6 and the packages pinned in `renv.lock` (`renv::restore(lockfile = "analysis_v2/renv.lock")`
  installs them into a project library; it does not modify your user library).
- ENDES raw modules (SPSS): REC0111, REC21, REC41, REC42 and RE516171 for 2016-2022. They are never
  versioned. Copy `paths.example.yaml` to `paths.local.yaml` and set:
  - `raw_format: "sav_dirs"` with `raw_dir` pointing to `<raw_dir>/<year>/<MODULE>.sav`, or
  - `raw_format: "zip_vault"` with `raw_dir` pointing to a folder of INEI portal ZIPs
    (`<raw_dir>/<year>/portal/*.zip`).
  The environment variables `ENDES_RAW` and `ENDES_RAW_FORMAT` override the file.

All paths are resolved with `here()` from the repository root. Individual-level derived files go to
`analysis_v2/data/` (not versioned); aggregate results go to `results_v2/`.

## Run order

Run from the repository root, in this order (total about 3 hours on a laptop):

| Script | What it does | Main outputs (`results_v2/`) |
|---|---|---|
| `R/00b_tabulate_codes.R` | Tabulates numeric codes and value labels of every variable by year | `code_tabs.csv`, `var_labels.csv`, `v191_scale_by_year.csv` |
| `R/01_build_data.R` | Reads the raw modules by numeric code, builds the analysis file and the selection flow | `flow_v2.csv`, `diag_mapping_v1_vs_code.csv` |
| `R/02_estimate.R` | Reproduces the 2024 analysis (scenario S0) and applies each data-handling correction | `scenarios.csv`, `scenarios_diagnostics.csv` |
| `R/03_compare_replication.R` | Compares S0 and the unmodified 2024 code with the published results | `replication_*.csv` |
| `R/04_report_tables.R` | Tables for the scenario report | `report_tables.md` |
| `R/05_m1_naive.R` | Final specification (M1) with multiple imputation (m = 20) and fixed-weight variance | `m1_naive.csv`, `flow_v2.csv` (M1 rows) |
| `R/06_mest.R` | Main analysis: M1 with M-estimation, 5 imputations, Rubin's rules; validations | `m1_mest.csv`, `validation_mest_m1*.csv` |
| `R/07_mest_tables.R` | Tables for the M-estimation section | `m1_mest_report_tables.md` |
| `R/08_sens_f207.R` | Doubly robust (AIPW) estimator, children up to 24 months, E-values | `sens_f207.csv`, `validation_aipw.csv` |
| `R/09_manuscript_outputs.R` | Manuscript tables, figures and numbers for M1 (now a sensitivity analysis) | `manuscript/*_m1.*` |
| `R/10_sens_c09.R` | Doubly robust and entropy-balancing estimators under M1 | `sens_c09*.csv` |
| `R/11_m2_design.R` | Design stage of the main analysis M2 (adds ENDES natural region to the propensity score): balance only, no outcomes | `m2_design_balance.csv`, `m2_design_summary.csv` |
| `R/12_m2_estimate.R` | Main analysis M2 with M-estimation, 5 imputations, all sensitivity analyses | `m2_mest.csv`, `m2_rules.csv`, `m2_validation.csv` |
| `R/13_manuscript_outputs_m2.R` | Manuscript tables, figures and numbers for M2 | `manuscript/*_m2.*` |
| `R/15a_figure_data_m2.R` | Aggregated curves (propensity score densities, ECDFs) used by the figures | `manuscript/figdata_*_m2.csv` |
| `R/15_figures_bmc.R` | Final figures formatted for BMC (forest table of effects, robustness by estimator, balance, PS, ECDF), PDF and PNG | `manuscript/fig2_*`, `fig3_*`, `figS_*_m2.*` |
| `R/16_flow_bmc.R` | STROBE flow diagram (Fig. 1) formatted for BMC, PDF and PNG | `manuscript/fig1_flow_m2.*` |

Helper files: `R/00_setup.R` (paths, seed, reading functions), `R/mest_functions.R` (estimating
equations, influence functions, Rubin's rules, E-values), `R/m1_data.R` (analysis sample and design frame).

## Main specification (M2 = M1 + natural region)

The main analysis is M2: the M1 specification below plus the ENDES natural region (Metropolitan Lima, rest of
coast, highlands, Amazon) and its interaction with urban/rural area in the propensity score. M1 is reported as
the pre-specified sensitivity analysis.

### M1

- Mother tongue coded from the numeric code of each survey round.
- Wealth: within-year weighted percentile of the wealth factor score, restricted cubic spline.
- Parity: birth order 1 / 2-3 / 4+.
- Place of delivery coded by numeric code, following the INEI definition (private doctor's office counts
  as a health facility).
- Mothers whose most recent child had died are included.
- Mother tongue and employment, not asked in the 2020-2021 telephone questionnaire, are multiply imputed.

## Reproducibility

The seed is fixed (`SEED = 20261130` in `00_setup.R`); session information is saved in
`results_v2/sessioninfo_mest.txt` and `results_v2/sessioninfo_f207.txt`.
