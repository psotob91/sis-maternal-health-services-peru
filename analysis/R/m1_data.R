# Construcción de la muestra M1 parametrizada por la edad
# máxima del último hijo (12 meses en el análisis principal; 24 meses en la sensibilidad),
# y marco de diseño completo. Requiere 00_setup.R.

INEI_32 <- TRUE   # m15 = 32 (consultorio médico privado) institucional, definición INEI

load_lb <- function() {
  readRDS(file.path(DATA_DIR, "last_births.rds")) %>%
    mutate(period = if_else(year <= 2019, "2016-2019", "2020-2022"),
           working = case_when(v731 == 0 ~ "No trabaja", v731 %in% 1:3 ~ "Trabaja"))
}

build_m1 <- function(lb, max_age = 12) {
  fac_main <- if (INEI_32) "fac_c4b" else "fac_c4"; fac_alt <- if (INEI_32) "fac_c4" else "fac_c4b"
  lb %>% filter(midx == 1, v015 == 1, v012 >= 15, is.na(etnia_c) | etnia_c != "Extranjera",
                !is.na(age_m_all), age_m_all <= max_age, !is.na(tto_c), !is.na(v106), !is.na(v502),
                !is.na(tipo_c), !is.na(parity3), !is.na(sex_c), !is.na(wealth_rank)) %>%
    transmute(
      year, caseid, period, suppsu, supstrata, wgn_fin, tto = tto_c, age_m = age_m_all, child_dead,
      edad = v012, region = factor(region), area = factor(area), educ = factor(educ),
      ocup = factor(working), etnia = factor(etnia_c, levels = c("Castellano", "Quechua", "Aymara/otras nativas")),
      wealth_rank, wealth_z, wealth_q, marital = factor(marital), yearf = factor(year),
      ch_tipo_nac = factor(tipo_c), parity3, ch_sex = factor(sex_c), reduced = is.na(etnia_c) | is.na(working),
      y_anc1 = anc1, y_anc4 = anc4, y_anc6 = anc6, y_anc_num = anc_num, y_parto = parto_c,
      y_fac = .data[[fac_main]], y_facsk = .data[[sub("fac_", "facsk_", fac_main)]],
      y_pn2 = pn2_c, y_pn7 = pn7_c, y_pn30 = pn30_c,
      y_anc1_c7 = anc1_c7, y_anc4_c7 = anc4_c7, y_anc6_c7 = anc6_c7,
      y_pn2_c8 = pn2_c8, y_pn7_c8 = pn7_c8, y_pn30_c8 = pn30_c8,
      y_fac_alt = .data[[fac_alt]], y_facsk_alt = .data[[sub("fac_", "facsk_", fac_alt)]])
}

MAIN_Y <- c("y_anc1", "y_anc4", "y_anc6", "y_anc_num", "y_parto", "y_fac", "y_facsk", "y_pn2", "y_pn7", "y_pn30")
PS_F <- tto ~ rcs(edad, 5) + region + area + educ + ocup + etnia + rcs(wealth_rank, 5) + marital + yearf +
  ch_tipo_nac + parity3 + ch_sex

build_frame <- function() {
  map_dfr(YEARS, function(y) {
    w <- read_endes(y, "REC0111", c("caseid", "v005", "v015", "v021", "v022", "v024", "v025"))
    tibble(year = y, caseid = w$caseid, v015 = num(w$v015), v005 = num(w$v005), v021 = num(w$v021),
           v022_l = lab(w$v022), region = strip_acc(lab(w$v024)), v025_l = lab(w$v025))
  }) %>% filter(v015 == 1, !is.na(v005)) %>%
    mutate(area = case_when(v025_l == "Rural" ~ "Rural", v025_l %in% c("Urban", "Urbana", "Urbano") ~ "Urbano"),
           suppsu = paste0(year, "-", v021),
           supstrata = paste0(year, "-", if_else(year %in% 2016:2017, paste0(region, "-", area), v022_l)),
           period = if_else(year <= 2019, "2016-2019", "2020-2022"), wt = v005 / 1e6)
}

# Imputación para el modelo sin región natural (M1): lengua (polyreg) y trabajo (logreg)
impute_m1 <- function(d, m, seed) {
  v <- d %>% mutate(lw = log(wgn_fin)) %>%
    select(tto, edad, region, area, educ, ocup, etnia, wealth_rank, marital, yearf, ch_tipo_nac,
           parity3, ch_sex, lw, y_anc_num, y_anc6, y_parto, y_fac, y_pn7, y_pn7_c8, y_anc4_c7)
  meth <- mice::make.method(v)
  meth["etnia"] <- "polyreg"; meth["ocup"] <- "logreg"
  for (k in c("y_anc6", "y_parto", "y_fac", "y_pn7", "y_pn7_c8", "y_anc4_c7")) {
    v[[k]] <- factor(v[[k]]); meth[k] <- if (any(is.na(v[[k]]))) "logreg" else ""
  }
  meth["y_anc_num"] <- if (any(is.na(v$y_anc_num))) "pmm" else ""
  mice::mice(v, m = m, method = meth, maxit = 15, printFlag = FALSE, seed = seed)
}

# ---- región natural ENDES (SHREGION, RECH23), para M2 ------------------------------------
# Unión por hogar: hhid = caseid sin los 3 caracteres finales (n.º de línea). Se mapea por CÓDIGO
# (1 Lima Metropolitana, 2 Resto Costa, 3 Sierra, 4 Selva); la etiqueta se verifica por año.
read_shregion <- function() {
  map_dfr(YEARS, function(y) {
    h <- read_endes(y, "RECH23", c("hhid", "shregion"))
    tibble(year = y, hh = trimws(h$hhid), shregion_code = num(h$shregion), shregion_lab = lab(h$shregion))
  })
}
MACRO_LEVELS <- c("Lima Metropolitana", "Resto Costa", "Sierra", "Selva")
add_macro <- function(d, shreg) {
  d %>% mutate(hh = trimws(substr(caseid, 1, nchar(caseid) - 3))) %>%
    left_join(shreg, by = c("year", "hh")) %>%
    mutate(macro = factor(MACRO_LEVELS[shregion_code], levels = MACRO_LEVELS))
}
PS_F_M2 <- update(PS_F, . ~ . + macro)

# Imputación para el modelo principal (M2): igual que impute_m1 más la región natural
impute_m2 <- function(d, m, seed) {
  v <- d %>% mutate(lw = log(wgn_fin)) %>%
    select(tto, edad, region, area, macro, educ, ocup, etnia, wealth_rank, marital, yearf, ch_tipo_nac,
           parity3, ch_sex, lw, y_anc_num, y_anc6, y_parto, y_fac, y_pn7, y_pn7_c8, y_anc4_c7)
  meth <- mice::make.method(v); meth["etnia"] <- "polyreg"; meth["ocup"] <- "logreg"
  for (k in c("y_anc6", "y_parto", "y_fac", "y_pn7", "y_pn7_c8", "y_anc4_c7")) {
    v[[k]] <- factor(v[[k]]); meth[k] <- if (any(is.na(v[[k]]))) "logreg" else ""
  }
  meth["y_anc_num"] <- if (any(is.na(v$y_anc_num))) "pmm" else ""
  mice::mice(v, m = m, method = meth, maxit = 15, printFlag = FALSE, seed = seed)
}
