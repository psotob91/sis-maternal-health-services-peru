# Paso 2: lee ENDES 2016-2022 desde los .SAV (por CÓDIGO numérico) y construye un archivo
# mujer x nacimiento con la exposición, los desenlaces, las covariables, los pesos y el diseño.
# Además guarda el flujo de selección (results/flow.csv) y diagnósticos por año.
#
# Supuestos (verificados con results/code_tabs.csv, generado por 00b_tabulate_codes.R):
#   - v131 (lengua materna) tiene listas de códigos distintas: 2016 1 castellano, 2 quechua,
#     3 aymara, 4 otra indígena, 5 extranjera; 2017-2022 1 quechua, 2 aimara, 3-9 nativas,
#     10 castellano, 11 portugués, 12 otra extranjera.
#   - v191 viene x1e5 en 2016-2017 y en unidades desde 2018 (resumen por año en
#     results/v191_scale_by_year.csv).
#   - m70-m72 = control del RECIÉN NACIDO (etiqueta de variable "Baby postnatal check" /
#     "Control postnatal del bebé" / "le hicieron al bebé"); m66-m68 = control de la MADRE
#     después del parto (m62-m64 vacíos en todas las rondas).
#   - m15: mismo código, distinta etiqueta según año (27 municipal, 41 ONG, 42 iglesia).
#   - Identificadores: caseid solo se usa dentro de cada año (no hay panel).

source(here::here("analysis", "R", "00_setup.R"))

# ---- 1. Lectura -------------------------------------------------------------------------
V_W   <- c("caseid", "v005", "v008", "v012", "v013", "v015", "v021", "v022", "v024", "v025",
           "v106", "v131", "v190", "v191")
V_M   <- c("caseid", "midx", "m2a", "m2b", "m2c", "m2n", "m14", "m15", "m3a", "m3b", "m3c",
           "m66", "m67", "m68", "m70", "m71", "m72")
V_I   <- c("caseid", "v481", "v481d", "v481e", "v481f", "v481g", "v481h", "v481x")
V_R   <- c("caseid", "v502", "v731")
V_B   <- c("caseid", "bidx", "bord", "b0", "b3", "b4", "b5", "b8")
LABV  <- c("v013", "v015", "v024", "v025", "v106", "v131", "v022", "v502", "v731", "v481",
           "v481d", "v481e", "v481f", "v481g", "v481h", "v481x", "m2a", "m2b", "m2c", "m2n",
           "m3a", "m3b", "m3c", "m15", "m70", "m72", "b0", "b4")

to_lab_num <- function(d) {
  for (v in intersect(LABV, names(d))) d[[paste0(v, "_l")]] <- lab(d[[v]])
  d %>% mutate(across(-any_of(c("caseid", "year", paste0(LABV, "_l"))), num))
}

read_year <- function(y) {
  w <- read_endes(y, "REC0111", V_W) %>% to_lab_num()
  m <- read_endes(y, "REC41", V_M) %>% to_lab_num()
  i <- read_endes(y, "REC42", V_I) %>% to_lab_num()
  r <- read_endes(y, "RE516171", V_R) %>% to_lab_num()
  b <- read_endes(y, "REC21", V_B) %>% to_lab_num()
  stopifnot(!anyDuplicated(w$caseid), !anyDuplicated(i$caseid), !anyDuplicated(r$caseid))
  # within-round weighted percentile rank of v191 (women level, v005)
  ok <- !is.na(w$v191) & !is.na(w$v005)        # 2016: 996 non-interviewed women have v191 NA
  o <- order(w$v191[ok])
  rk <- rep(NA_real_, nrow(w)); tmp <- numeric(sum(ok))
  tmp[o] <- cumsum(w$v005[ok][o]) / sum(w$v005[ok])
  rk[ok] <- tmp
  w$wealth_rank <- rk
  n_rec41 <- nrow(m)
  d <- w %>%
    left_join(m, by = c("caseid", "year")) %>%
    left_join(r, by = c("caseid", "year")) %>%
    left_join(i, by = c("caseid", "year")) %>%
    left_join(b, by = c("caseid", "year", "midx" = "bidx"))
  attr(d, "n_rec41") <- n_rec41
  d
}
yl <- map(YEARS, read_year)
n_rec41 <- tibble(year = YEARS, n_rec41 = map_int(yl, ~ attr(.x, "n_rec41")))
datos <- bind_rows(yl)
rm(yl)

# ---- 2. Visitas prenatales, área, educación, estado civil, diseño y pesos ---------------------
# postnatal timing (m71 = newborn, m67 = mother): 1xx hours, 2xx days, 3xx weeks
time_days <- function(t) case_when(t %in% 100:199 ~ (t - 100) / 24, t %in% 200:230 ~ (t - 200),
                                   t %in% 301:308 ~ (t - 300) * 7, TRUE ~ NA_real_)
datos <- datos %>%
  mutate(
    # visitas prenatales (98 = no sabe); sin ninguna visita según m2n -> 0
    anc_num = as.integer(if_else(m14 == 98, NA_real_, m14)),
    anc_num = if_else(m2n_l %in% c("Si: no le importa", "Sí", "Yes: no care"), 0L, anc_num),
    anc1 = as.numeric(anc_num >= 1), anc4 = as.numeric(anc_num >= 4),
    anc6 = as.numeric(anc_num >= 6),
    t_nb = time_days(m71),
    area = case_when(v025_l == "Rural" ~ "Rural", v025_l %in% c("Urban", "Urbana", "Urbano") ~ "Urbano"),
    educ = case_when(v106_l %in% c("Higher", "Superior", "Mayor") ~ "Superior",
                        v106_l %in% c("No education", "Sin educación") ~ "No educación",
                        v106_l %in% c("Primary", "Primario", "Primaria") ~ "Primaria",
                        v106_l %in% c("Secondary", "Secundaria", "Secundario") ~ "Secundaria"),
    marital = case_when(v502_l %in% c("Actualmente casada", "Currently married") ~ "Actual",
                           v502_l %in% c("Anteriormente casada", "Formerly married") ~ "Anterior",
                           v502_l %in% c("Never married", "Nunca casada") ~ "Nunca"),
    region = strip_acc(v024_l),
    # diseño: PSU year-v021; strata region x area 2016-17 and v022 2018-22
    suppsu = paste0(year, "-", v021),
    strata = if_else(year %in% 2016:2017, paste0(region, "-", area), v022_l),
    supstrata = paste0(year, "-", strata),
    strata_c6 = paste0(year, "-", if_else(year %in% 2016:2017, paste0(region, "-", v022), v022_l)),
    wgn = v005 / 1e6
  )

# pesos para juntar años: peso de cada año x población / suma de pesos del año
# Fuente: INEI, Boletín de Análisis Demográfico n.º 37 (2009), proyecciones con base en el censo 2007,
# población femenina al 30 de junio (12-14 años = mitad del grupo 10-14):
#   2016-2017: 15-49 años en 2015 (cuadro 3.18); 2018-2019: lo anterior + 1431027 / 2 - 548939 (resta sin
#   motivo documentado); 2020-2022: 12-49 años en 2020 (cuadro 3.21).
# Con la población de 15-49 de cada año (16_variance_design_weights.R, W1) los resultados apenas cambian.
pop <- c(`2016` = 8310107, `2017` = 8310107, `2018` = 8476682, `2019` = 8476682,
         `2020` = 9436445, `2021` = 9436445, `2022` = 9436445)
datos <- datos %>% group_by(year) %>% mutate(total_sample = sum(wgn, na.rm = TRUE)) %>% ungroup() %>%
  mutate(wgdn = wgn * pop[as.character(year)] / total_sample)
datos$wgn_fin <- datos$wgdn * sum(unique(datos$total_sample)) / sum(pop)

# ---- 3. Exposición, desenlaces y covariables por código ------------------------------------------------
tongue_code <- function(year, code) case_when(
  is.na(code) ~ NA_character_,
  year == 2016 & code == 1 ~ "Castellano", year == 2016 & code == 2 ~ "Quechua",
  year == 2016 & code %in% 3:4 ~ "Aymara/otras nativas", year == 2016 & code == 5 ~ "Extranjera",
  year >= 2017 & code == 10 ~ "Castellano", year >= 2017 & code == 1 ~ "Quechua",
  year >= 2017 & code %in% 2:9 ~ "Aymara/otras nativas", year >= 2017 & code %in% 11:12 ~ "Extranjera",
  TRUE ~ "UNMAPPED")
pn_code <- function(k, chk, who, tt) case_when(           # chk 1/0, who 11-13 skilled
  chk == 1 & who %in% 11:13 & tt <= k ~ 1,
  chk == 1 & who %in% 11:13 & tt > k ~ 0,
  chk == 1 & who %in% c(14, 15, 21, 96) ~ 0,
  chk == 0 ~ 0,
  TRUE ~ NA_real_)

datos <- datos %>%
  mutate(
    etnia_c = tongue_code(year, v131),
    wealth_z = if_else(year %in% 2016:2017, v191 / 1e5, v191),
    wealth_q = factor(v190, levels = 1:5),
    parity3 = factor(case_when(bord == 1 ~ "1", bord %in% 2:3 ~ "2-3", bord >= 4 ~ "4+"),
                     levels = c("1", "2-3", "4+")),
    tipo_c = case_when(b0 == 0 ~ "Unico", b0 > 0 ~ "Multiple"),
    sex_c = case_when(b4 == 1 ~ "Varon", b4 == 2 ~ "Mujer"),
    age_m_all = v008 - b3,                                # incluye hijos fallecidos
    child_dead = case_when(b5 == 0 ~ 1, b5 == 1 ~ 0),
    # lugar del parto: fac_c4b incluye el consultorio médico privado (m15 = 32; definición INEI); fac_c4 no
    fac_c4 = case_when(m15 %in% c(21:27, 31, 41, 42) ~ 1, m15 %in% c(11, 12, 32, 96) ~ 0),
    fac_c4b = case_when(m15 %in% c(21:27, 31, 32, 41, 42) ~ 1, m15 %in% c(11, 12, 96) ~ 0),
    parto_c = case_when(m3a == 1 | m3b == 1 | m3c == 1 ~ 1, m3a == 0 & m3b == 0 & m3c == 0 ~ 0),
    facsk_c4 = case_when(parto_c + fac_c4 == 2 ~ 1, parto_c + fac_c4 <= 1 ~ 0),
    facsk_c4b = case_when(parto_c + fac_c4b == 2 ~ 1, parto_c + fac_c4b <= 1 ~ 0),
    # variante: >= k visits AND at least one visit with skilled personnel (m2a doctor, m2b nurse,
    #     m2c obstetrician); no visits (anc_num 0) -> 0
    anc_sk = case_when(m2a == 1 | m2b == 1 | m2c == 1 ~ 1, anc_num == 0 ~ 0,
                       m2a == 0 & m2b == 0 & m2c == 0 ~ 0),
    anc1_c7 = case_when(anc_num == 0 ~ 0, !is.na(anc_num) & !is.na(anc_sk) ~ as.numeric(anc_num >= 1 & anc_sk == 1)),
    anc4_c7 = case_when(anc_num == 0 ~ 0, !is.na(anc_num) & !is.na(anc_sk) ~ as.numeric(anc_num >= 4 & anc_sk == 1)),
    anc6_c7 = case_when(anc_num == 0 ~ 0, !is.na(anc_num) & !is.na(anc_sk) ~ as.numeric(anc_num >= 6 & anc_sk == 1)),
    # newborn postnatal check by code (m70 any check, m71 timing, m72 who)
    pn2_c = pn_code(2, m70, m72, t_nb), pn7_c = pn_code(7, m70, m72, t_nb),
    pn30_c = pn_code(30, m70, m72, t_nb),
    # variante: maternal postnatal check (m66 any check after delivery, m67 timing, m68 who)
    t_mo = time_days(m67),
    pn2_c8 = pn_code(2, m66, m68, t_mo), pn7_c8 = pn_code(7, m66, m68, t_mo),
    pn30_c8 = pn_code(30, m66, m68, t_mo),
    # exposición: solo SIS frente a ningún seguro
    no_other = v481d %in% 0 & v481e %in% 0 & v481f %in% 0 & v481h %in% 0 & v481x %in% 0,
    tto_c = case_when(v481 == 1 & v481g == 1 & no_other ~ 1, v481 == 0 & no_other ~ 0)
  )
stopifnot(!any(datos$etnia_c == "UNMAPPED", na.rm = TRUE))

# ---- 4. Faltantes por año (últimos nacimientos, midx == 1) ---------------------------------
lb <- datos %>% filter(midx == 1)
na_by_year <- lb %>% group_by(year) %>%
  summarise(n_last_birth = n(), v015_complete = sum(v015 == 1, na.rm = TRUE),
            across(c(v481, v731, v502, v131, v106, m14, m70, m66, b3, b8),
                   ~ sum(is.na(.x)), .names = "na_{.col}"),
            dead_child = sum(child_dead == 1, na.rm = TRUE))
write_csv(na_by_year, file.path(RES_DIR, "na_by_year_last_birth.csv"))

# ---- 5. Flujo de selección (STROBE) ------------------------------------------------------
period_of <- function(y) if_else(y <= 2019, "2016-2019", "2020-2022")
births <- datos %>% filter(!is.na(midx))               # = filas de REC41 (nacimientos de los 5 años previos)
stopifnot(all(count(births, year)$n == n_rec41$n_rec41))
steps <- list(
  "1 Nacimientos 5 años previos (REC41)" = function(d) d,
  "2 Último nacimiento (midx == 1)" = function(d) filter(d, midx == 1),
  "3 Entrevista completa (v015 == 1)" = function(d) filter(d, v015 == 1),
  "4 Edad 15-49 (v012 >= 15)" = function(d) filter(d, v012 >= 15),
  "5 Lengua materna no extranjera (por código; faltantes retenidos e imputados)" = function(d) filter(d, is.na(etnia_c) | etnia_c != "Extranjera"),
  "6 Niño <= 12 meses (v008 - b3; vivos y fallecidos)" = function(d) filter(d, !is.na(age_m_all), age_m_all <= 12),
  "7 Solo SIS o ningún seguro" = function(d) filter(d, !is.na(tto_c)),
  "8 Covariables del PS completas (salvo lengua y trabajo, imputadas)" = function(d) filter(d, !is.na(v106), !is.na(v502), !is.na(tipo_c), !is.na(parity3), !is.na(sex_c), !is.na(wealth_rank))
)
cur <- births; out <- list()
for (k in seq_along(steps)) {
  cur <- steps[[k]](cur)
  out[[k]] <- cur %>% count(year, name = "n") %>% mutate(step_no = k, step = names(steps)[k])
}
flow <- bind_rows(out) %>% mutate(period = period_of(year), year = as.character(year))
flow <- bind_rows(flow, flow %>% group_by(period, step_no, step) %>% summarise(n = sum(n)) %>% mutate(year = "Total")) %>%
  arrange(period, year, step_no) %>% group_by(period, year) %>% mutate(n_excluded = lag(n) - n) %>% ungroup() %>%
  select(period, year, step_no, step, n, n_excluded)
# auxiliary: within step 6, how many were excluded only because the child had died
aux <- births %>% filter(midx == 1, v015 == 1, v012 >= 15, !is.na(etnia_c), etnia_c != "Extranjera",
                         !is.na(age_m_all), age_m_all <= 12) %>%
  count(year, child_dead) %>% mutate(period = period_of(year))
write_csv(flow, file.path(RES_DIR, "flow.csv"))
write_csv(aux, file.path(RES_DIR, "flow_dead_children_aux.csv"))

# ---- 6. Guardar --------------------------------------------------------------------------
keep <- c("year", "caseid", "midx", "v012", "v015", "etnia_c", "age_m_all", "child_dead", "tto_c", "region", "area",
          "educ", "marital", "wealth_z", "wealth_rank", "wealth_q", "tipo_c", "sex_c", "parity3", "bord",
          "v106", "v731", "v502", "v190", "anc_num", "anc1", "anc4", "anc6", "parto_c", "fac_c4", "fac_c4b",
          "facsk_c4", "facsk_c4b", "anc1_c7", "anc4_c7", "anc6_c7", "pn2_c", "pn7_c", "pn30_c", "pn2_c8", "pn7_c8",
          "pn30_c8", "suppsu", "supstrata", "strata_c6", "wgn", "wgn_fin")
saveRDS(births %>% filter(midx == 1) %>% select(all_of(keep)), file.path(DATA_DIR, "last_births.rds"))
message("Hecho. Muestra analítica: ", paste(flow %>% filter(year == "Total", step_no == 8) %>% pull(n), collapse = " / "))
