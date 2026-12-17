# Pipeline of the analysis (targets). From the repository root:
#   targets::tar_make()         runs only what is missing or out of date
#   targets::tar_outdated()     lists what is out of date, without running it
#   targets::tar_visnetwork()   draws the dependency graph (needs the visNetwork package)
#   targets::tar_destroy()      forgets everything: the next tar_make() runs the whole analysis again
#
# Each step runs one script of analysis/R in a clean R session. A step is run again when any of these changes:
# its script, the shared functions, the survey files, the versions of R and of the packages it uses, the outputs of
# the steps it depends on, or its own output files (for example, if one is edited or deleted).
library(targets)
source("analysis/pipeline.R")
tar_option_set(error = "stop")

# step = (script, steps it depends on, does it read the survey files?)
steps <- list(
  codes            = list("01_tabulate_codes.R", NULL, TRUE),
  data             = list("02_build_data.R", NULL, TRUE),
  m1_imputation    = list("03_imputation_without_region.R", "data", FALSE),
  m1_main          = list("04_model_without_region.R", c("data", "m1_imputation"), TRUE),
  m1_estimators    = list("05_estimators_without_region.R", c("data", "m1_imputation"), TRUE),
  m2_design        = list("06_propensity_score_specification.R", "data", TRUE),
  m2_main          = list("07_main_analysis.R", c("data", "m2_design"), TRUE),
  tables           = list("08_manuscript_tables.R", c("data", "m1_main", "m2_design", "m2_main"), TRUE),
  figure_data      = list("09_figure_data.R", c("data", "m2_design"), TRUE),
  figures          = list("10_figures.R", c("m1_main", "m2_main", "tables", "figure_data"), FALSE),
  flow_diagram     = list("11_flow_diagram.R", "tables", FALSE),
  exposure_q413    = list("12_exposure_question_413.R", c("data", "m2_design", "m2_main"), TRUE),
  nationality      = list("13_nationality_place_of_delivery.R", c("data", "m2_design", "m2_main"), TRUE),
  reporting        = list("14_reporting_tables.R", c("data", "m1_main", "m1_estimators", "m2_design", "m2_main", "tables"), TRUE),
  evalues          = list("15_evalues.R", c("data", "m2_design", "m2_main"), TRUE),
  variance_design  = list("16_variance_design_weights.R", c("data", "m2_design", "m2_main"), TRUE)
)

list(
  tar_target(raw_files, raw_data_files(), format = "file"),
  tar_target(manifest, "analysis/data_manifest.csv", format = "file"),
  tar_target(raw_check, check_raw_data(raw_files, manifest)),
  tar_target(shared_code, SHARED, format = "file"),
  lapply(names(steps), step_targets, steps = steps, ip = installed.packages())
)
