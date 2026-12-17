# Paso 3: imputación múltiple de lengua materna y trabajo para el modelo sin región natural (M1), 2020-2022.
# Estas dos covariables no se preguntaron en el cuestionario reducido de 2020-2021. mice con m = 20; el
# análisis usa las 5 primeras imputaciones (las cadenas son independientes).
# Supuestos:
#   - Las mujeres con v131 faltante no hablan una lengua extranjera (~0.2 % en el resto de la muestra).
#   - MAR dado tratamiento, covariables del PS, desenlaces, año, departamento y peso muestral.
#   - Los desenlaces entran como predictores; el análisis usa solo los desenlaces observados.
# Salidas: analysis/data/mice_m1_2020-2022.rds, results/m1_imputation_check.csv
source(here::here("analysis", "R", "00_setup.R"))
source(here("analysis", "R", "m1_data.R"))
suppressPackageStartupMessages(library(mice))
M_IMP <- 20
per <- "2020-2022"
all_periods <- build_m1(load_lb(), 12)
stopifnot(!any(all_periods$reduced[all_periods$period == "2016-2019"]))
d <- all_periods %>% filter(period == per) %>% droplevels()
set.seed(SEED)
imp <- impute_m1(d, M_IMP, SEED)
saveRDS(imp, file.path(DATA_DIR, paste0("mice_m1_", per, ".rds")))
obs <- d %>% filter(!reduced); sets <- map(seq_len(M_IMP), ~ complete(imp, .x))
chk <- map_dfr(c("etnia", "ocup"), function(v) tibble(
  var = v, level = levels(d[[v]]), observed = as.numeric(prop.table(table(obs[[v]]))),
  imputed = map_dbl(levels(d[[v]]), function(l) mean(map_dbl(sets, ~ mean(.x[[v]][d$reduced] == l))))))
write_csv(chk %>% mutate(period = per, n_reduced = sum(d$reduced)), file.path(RES_DIR, "m1_imputation_check.csv"))
message("Hecho")
