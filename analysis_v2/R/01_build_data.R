# analysis_v2 — paso 1: lee ENDES 2016-2022 desde los .SAV crudos (por CÓDIGO numérico) y
# construye un archivo mujer x nacimiento con:
#   (a) las variables de v1 reconstruidas EXACTAMENTE con la lógica 2024 (comparación de
#       etiquetas, sufijo _v1) para el escenario S0, y
#   (b) las variables corregidas por código (C1-C8) para los escenarios corregidos.
# Además guarda el flujo de selección (results_v2/flow_v2.csv) y diagnósticos por año.
#
# Supuestos (verificados con results_v2/code_tabs.csv, generado por 00b_tabulate_codes.R):
#   - v131 (lengua materna) tiene listas de códigos distintas: 2016 1 castellano, 2 quechua,
#     3 aymara, 4 otra indígena, 5 extranjera; 2017-2022 1 quechua, 2 aimara, 3-9 nativas,
#     10 castellano, 11 portugués, 12 otra extranjera.
#   - v191 viene x1e5 en 2016-2017 y en unidades desde 2018 (resumen por año en
#     results_v2/v191_scale_by_year.csv).
#   - m70-m72 = control del RECIÉN NACIDO (etiqueta de variable "Baby postnatal check" /
#     "Control postnatal del bebé" / "le hicieron al bebé"); m66-m68 = control de la MADRE
#     después del parto (m62-m64 vacíos en todas las rondas).
#   - m15: mismo código, distinta etiqueta según año (27 municipal, 41 ONG, 42 iglesia).
#   - Identificadores: caseid solo se usa dentro de cada año (no hay panel).

source(here::here("analysis_v2", "R", "00_setup.R"))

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
  # within-round weighted percentile rank of v191 (women level, v005) — C2b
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

# ---- 2. Variables v1 (lógica 2024 sobre etiquetas; S0) ------------------------------------
yes_l <- c("Yes", "Si", "Sí")
skilled_l <- c("Doctor", "Enfermera", "Médico", "Nurse", "Obstetra", "Obstetras", "Obstetrician")
unsk_l <- c("Comadrona/partera", "Encargado de parto tradicional", "Health worker",
            "Health worker (Technical Nurse)", "Promotor de la salud", "Trabajador de salud",
            "Traditional birth attendant", "Técnico de enfermería", "Técnico en enfermería",
            "Other", "Otro")
fac1_l <- c(" Clínica/Posta de ONG", "Center/Post ESSALUD", "Center/Posta ESSALUD",
            "Centro de salud MINSA", "Centro, posta ESSALUD", "Clinic/Post NGO", "Clínica privada",
            "Clínica/Posta ONG", "Health center MINSA", "Health post MINSA", "Hospital ESSALUD",
            "Hospital FF. AA. PNP", "Hospital MINSA", "Hospital/Otro de la Iglesia",
            "Hospital/otro de la Municipalidad", "Posta de salud MINSA", "Private clinic",
            "Puesto de salud MINSA")
fac0_l <- c("Respondents home", "Su domicilio", "Casa de la partera", "Church", "Domicilio de partera",
            "Iglesia", "Local Government", "Local Municipal", "Midwife's home", "OTHER", "Otro",
            "Private doctor", "Consultorio Médico privado", "Consultorio médico privado")

# postnatal timing (m71 = newborn, m67 = mother): 1xx hours, 2xx days, 3xx weeks
time_days <- function(t) case_when(t %in% 100:199 ~ (t - 100) / 24, t %in% 200:230 ~ (t - 200),
                                   t %in% 301:308 ~ (t - 300) * 7, TRUE ~ NA_real_)
pn_v1 <- function(k, m70l, m72l, tt) case_when(
  m70l %in% yes_l & m72l %in% skilled_l & tt <= k ~ 1,
  m70l %in% yes_l & m72l %in% skilled_l & tt > k ~ 0,
  m70l %in% yes_l & m72l %in% unsk_l ~ 0,
  m70l %in% "No" ~ 0,
  TRUE ~ NA_real_)

datos <- datos %>%
  mutate(
    # outcomes v1
    anc_num_v1 = as.integer(if_else(m14 == 98, NA_real_, m14)),
    anc_num_v1 = if_else(m2n_l %in% c("Si: no le importa", "Sí", "Yes: no care"), 0L, anc_num_v1),
    anc1_v1 = as.numeric(anc_num_v1 >= 1), anc4_v1 = as.numeric(anc_num_v1 >= 4),
    anc6_v1 = as.numeric(anc_num_v1 >= 6),
    parto_v1 = case_when(m3a_l %in% yes_l | m3b_l %in% yes_l | m3c_l %in% yes_l ~ 1,
                         m3a_l == "No" & m3b_l == "No" & m3c_l == "No" ~ 0),
    fac_v1 = case_when(m15_l %in% fac1_l ~ 1, m15_l %in% fac0_l ~ 0),
    facsk_v1 = case_when(parto_v1 + fac_v1 == 2 ~ 1, parto_v1 + fac_v1 <= 1 ~ 0),
    t_nb = time_days(m71),
    pn2_v1 = pn_v1(2, m70_l, m72_l, t_nb), pn7_v1 = pn_v1(7, m70_l, m72_l, t_nb),
    pn30_v1 = pn_v1(30, m70_l, m72_l, t_nb),
    # exposure v1
    seguro_v1 = case_when(v481_l == "No" ~ "No", v481_l %in% yes_l ~ "Si"),
    sis_v1 = case_when(seguro_v1 == "No" ~ "Ninguno", v481g_l %in% yes_l ~ "SIS"),
    otro_v1 = case_when(
      v481d_l %in% yes_l | v481e_l %in% yes_l | v481f_l %in% yes_l | v481h_l %in% yes_l |
        v481x_l %in% yes_l ~ "Otro",
      v481d_l == "No" & v481e_l == "No" & v481f_l == "No" & v481h_l == "No" & v481x_l == "No" ~ "Ningun otro"),
    tto_v1 = case_when(sis_v1 == "SIS" & otro_v1 == "Ningun otro" ~ 1,
                       sis_v1 == "Ninguno" & otro_v1 == "Ningun otro" ~ 0),
    # covariates / filters v1
    edadg_v1 = case_when(
      v013_l %in% c("De 12 a 14 años de edad", "12-14") ~ "12-14",
      v013_l %in% c("De 15 a 19 años de edad", "15-19", "De 20 a 24 años de edad", "20-24",
                    "De 25 a 29 años de edad", "25-29", "De 30 a 34 años de edad", "30-34",
                    "De 35 a 39 años de edad", "35-39", "De 40 a 44 años de edad", "40-44",
                    "De 45 a 49 años de edad", "45-49") ~ "15-49"),
    area_v1 = case_when(v025_l == "Rural" ~ "Rural", v025_l %in% c("Urban", "Urbana", "Urbano") ~ "Urbano"),
    educ_v1 = case_when(v106_l %in% c("Higher", "Superior", "Mayor") ~ "Superior",
                        v106_l %in% c("No education", "Sin educación") ~ "No educación",
                        v106_l %in% c("Primary", "Primario", "Primaria") ~ "Primaria",
                        v106_l %in% c("Secondary", "Secundaria", "Secundario") ~ "Secundaria"),
    etnia_v1 = case_when(v131_l %in% c("CASTELLANO", "Spanish speaker") ~ "Castellano",
                         v131_l == "Foreign language" ~ "Extranjero",
                         v131_l %in% c("Quechua", "QUECHUA") ~ "Quechua",
                         is.na(v131_l) ~ NA_character_,
                         TRUE ~ "Aymara/Otras lenguas originarias"),
    marital_v1 = case_when(v502_l %in% c("Actualmente casada", "Currently married") ~ "Actual",
                           v502_l %in% c("Anteriormente casada", "Formerly married") ~ "Anterior",
                           v502_l %in% c("Never married", "Nunca casada") ~ "Nunca"),
    ocup_v1 = case_when(v731_l == "No" ~ "No trabaja", is.na(v731_l) ~ NA_character_, TRUE ~ "Trabaja"),
    region = strip_acc(v024_l),
    tipo_v1 = case_when(b0_l %in% c("Nacimiento único", "Single birth", "Único de nacimiento") ~ "Unico",
                        is.na(b0_l) ~ NA_character_, TRUE ~ "Multiple"),
    numnac_v1 = case_when(
      tipo_v1 == "Unico" ~ "Solo 1",
      b0_l %in% c("1ero. de nacimiento múltiple", "1ro de múltiple", "1st of multiple") ~ "Solo 1",
      b0_l %in% c("2do de múltiple", "2do. de nacimineto múltipe", "2nd of multiple",
                  "3ero. de nacimiento múltiple", "3rd of multiple", "3ro de múltiple") ~ "2 o más"),
    sex_v1 = case_when(b4_l %in% c("Female", "Femenino", "Mujer") ~ "Mujer",
                       b4_l %in% c("Hombre", "Male", "Masculino") ~ "Varon"),
    # v1 excluded dead children: rec21 filtered b8 <= 5 before the join (b8 is NA if dead)
    alive_b8 = !is.na(b8) & b8 <= 5,
    age_m_v1 = if_else(alive_b8, v008 - b3, NA_real_),
    wealth_v1 = v191,                                   # mixed scales (H01)
    # design (v1): PSU year-v021; strata region x area 2016-17 and v022 2018-22
    suppsu = paste0(year, "-", v021),
    strata_v1 = if_else(year %in% 2016:2017, paste0(region, "-", area_v1), v022_l),
    supstrata = paste0(year, "-", strata_v1),
    strata_c6 = paste0(year, "-", if_else(year %in% 2016:2017, paste0(region, "-", v022), v022_l)),
    wgn = v005 / 1e6
  )

# v1 pooling weights (0_Import_Data.qmd:576-617), reproduced literally
pop <- c(`2016` = 8310107, `2017` = 8310107, `2018` = 8476682, `2019` = 8476682,
         `2020` = 9436445, `2021` = 9436445, `2022` = 9436445)
datos <- datos %>% group_by(year) %>% mutate(total_sample = sum(wgn, na.rm = TRUE)) %>% ungroup() %>%
  mutate(wgdn = wgn * pop[as.character(year)] / total_sample)
datos$wgn_fin <- datos$wgdn * sum(unique(datos$total_sample)) / sum(pop)

# ---- 3. Variables corregidas (por código) ------------------------------------------------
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
    numnac_c = case_when(b0 %in% 0:1 ~ "Solo 1", b0 >= 2 ~ "2 o más"),
    sex_c = case_when(b4 == 1 ~ "Varon", b4 == 2 ~ "Mujer"),
    age_m_all = v008 - b3,                                # C5: includes dead children
    child_dead = case_when(b5 == 0 ~ 1, b5 == 1 ~ 0),
    # C4: place of delivery by code; same code had different labels/meaning in v1
    fac_c4 = case_when(m15 %in% c(21:27, 31, 41, 42) ~ 1, m15 %in% c(11, 12, 32, 96) ~ 0),
    fac_c4b = case_when(m15 %in% c(21:27, 31, 32, 41, 42) ~ 1, m15 %in% c(11, 12, 96) ~ 0),
    parto_c = case_when(m3a == 1 | m3b == 1 | m3c == 1 ~ 1, m3a == 0 & m3b == 0 & m3c == 0 ~ 0),
    facsk_c4 = case_when(parto_c + fac_c4 == 2 ~ 1, parto_c + fac_c4 <= 1 ~ 0),
    facsk_c4b = case_when(parto_c + fac_c4b == 2 ~ 1, parto_c + fac_c4b <= 1 ~ 0),
    # C7: >= k visits AND at least one visit with skilled personnel (m2a doctor, m2b nurse,
    #     m2c obstetrician); no visits (anc_num 0) -> 0
    anc_sk = case_when(m2a == 1 | m2b == 1 | m2c == 1 ~ 1, anc_num_v1 == 0 ~ 0,
                       m2a == 0 & m2b == 0 & m2c == 0 ~ 0),
    anc1_c7 = case_when(anc_num_v1 == 0 ~ 0, !is.na(anc_num_v1) & !is.na(anc_sk) ~ as.numeric(anc_num_v1 >= 1 & anc_sk == 1)),
    anc4_c7 = case_when(anc_num_v1 == 0 ~ 0, !is.na(anc_num_v1) & !is.na(anc_sk) ~ as.numeric(anc_num_v1 >= 4 & anc_sk == 1)),
    anc6_c7 = case_when(anc_num_v1 == 0 ~ 0, !is.na(anc_num_v1) & !is.na(anc_sk) ~ as.numeric(anc_num_v1 >= 6 & anc_sk == 1)),
    # newborn postnatal check by code (identical construct to v1)
    pn2_c = pn_code(2, m70, m72, t_nb), pn7_c = pn_code(7, m70, m72, t_nb),
    pn30_c = pn_code(30, m70, m72, t_nb),
    # C8: maternal postnatal check (m66 any check after delivery, m67 timing, m68 who)
    t_mo = time_days(m67),
    pn2_c8 = pn_code(2, m66, m68, t_mo), pn7_c8 = pn_code(7, m66, m68, t_mo),
    pn30_c8 = pn_code(30, m66, m68, t_mo),
    # exposure by code (to check v1 label mapping)
    other_ins = (v481d %in% 1) | (v481e %in% 1) | (v481f %in% 1) | (v481h %in% 1) | (v481x %in% 1),
    no_other = v481d %in% 0 & v481e %in% 0 & v481f %in% 0 & v481h %in% 0 & v481x %in% 0,
    tto_c = case_when(v481 == 1 & v481g == 1 & no_other ~ 1, v481 == 0 & no_other ~ 0)
  )
stopifnot(!any(datos$etnia_c == "UNMAPPED", na.rm = TRUE))

# ---- 4. Diagnósticos: mapeo v1 vs código, por año (últimos nacimientos, midx == 1) ------
lb <- datos %>% filter(midx == 1)
diag <- bind_rows(
  lb %>% count(year, var = "v131", code = as.character(v131), label = v131_l, v1 = etnia_v1, v2 = etnia_c),
  lb %>% count(year, var = "m15", code = as.character(m15), label = m15_l, v1 = as.character(fac_v1), v2 = as.character(fac_c4)),
  lb %>% count(year, var = "tto", code = paste(v481, v481g, no_other), label = NA_character_,
               v1 = as.character(tto_v1), v2 = as.character(tto_c)),
  lb %>% count(year, var = "b0", code = as.character(b0), label = b0_l, v1 = tipo_v1, v2 = tipo_c),
  lb %>% count(year, var = "parto", code = paste(m3a, m3b, m3c), label = NA_character_,
               v1 = as.character(parto_v1), v2 = as.character(parto_c)),
  lb %>% count(year, var = "pn30", code = paste(m70, m72), label = paste(m70_l, m72_l),
               v1 = as.character(pn30_v1), v2 = as.character(pn30_c))
)
write_csv(diag, file.path(RES_DIR, "diag_mapping_v1_vs_code.csv"))

na_by_year <- lb %>% group_by(year) %>%
  summarise(n_last_birth = n(), v015_complete = sum(v015 == 1, na.rm = TRUE),
            across(c(v481, v731, v502, v131, v106, m14, m70, m66, b3, b8),
                   ~ sum(is.na(.x)), .names = "na_{.col}"),
            dead_child = sum(child_dead == 1, na.rm = TRUE))
write_csv(na_by_year, file.path(RES_DIR, "na_by_year_last_birth.csv"))

# ---- 5. Flujo de selección (STROBE) ------------------------------------------------------
period_of <- function(y) if_else(y <= 2019, "2016-2019", "2020-2022")
run_flow <- function(d, steps, version) {
  cur <- d; out <- list()
  for (k in seq_along(steps)) {
    cur <- steps[[k]](cur)
    out[[k]] <- cur %>% count(year, name = "n") %>% mutate(step_no = k, step = names(steps)[k])
  }
  o <- bind_rows(out) %>% mutate(period = period_of(year), year = as.character(year))
  o <- bind_rows(o, o %>% group_by(period, step_no, step) %>% summarise(n = sum(n)) %>% mutate(year = "Total"))
  o %>% arrange(period, year, step_no) %>% group_by(period, year) %>%
    mutate(n_excluded = lag(n) - n, version = version) %>% ungroup() %>%
    select(version, period, year, step_no, step, n, n_excluded)
}
births <- datos %>% filter(!is.na(midx))               # = REC41 rows (births in 5 years)
stopifnot(all(count(births, year)$n == n_rec41$n_rec41))

steps_s0 <- list(
  "1 Nacimientos 5 años previos (REC41)" = function(d) d,
  "2 Último nacimiento (midx == 1)" = function(d) filter(d, midx == 1),
  "3 Entrevista completa (v015)" = function(d) filter(d, v015_l %in% c("Completed", "Completa")),
  "4 Edad 15-49 (v013 != 12-14)" = function(d) filter(d, !is.na(edadg_v1), edadg_v1 != "12-14"),
  "5 Lengua materna no extranjera (v1: etiqueta; NA excluidos)" = function(d) filter(d, !is.na(etnia_v1), etnia_v1 != "Extranjero"),
  "6 Niño <= 12 meses (v1: vivo, b8 <= 5)" = function(d) filter(d, !is.na(age_m_v1), age_m_v1 <= 12),
  "7 Solo SIS o ningún seguro" = function(d) filter(d, !is.na(tto_v1)),
  "8 Covariables del PS completas" = function(d) filter(d, !is.na(ocup_v1), !is.na(educ_v1), !is.na(marital_v1),
                                                        !is.na(tipo_v1), !is.na(numnac_v1), !is.na(sex_v1), !is.na(wealth_v1))
)
steps_sall <- list(
  "1 Nacimientos 5 años previos (REC41)" = function(d) d,
  "2 Último nacimiento (midx == 1)" = function(d) filter(d, midx == 1),
  "3 Entrevista completa (v015 == 1)" = function(d) filter(d, v015 == 1),
  "4 Edad 15-49 (v012 >= 15)" = function(d) filter(d, v012 >= 15),
  "5 Lengua materna no extranjera (por código; NA excluidos)" = function(d) filter(d, !is.na(etnia_c), etnia_c != "Extranjera"),
  "6 Niño <= 12 meses (v008 - b3; vivos y fallecidos)" = function(d) filter(d, !is.na(age_m_all), age_m_all <= 12),
  "7 Solo SIS o ningún seguro" = function(d) filter(d, !is.na(tto_c)),
  "8 Covariables del PS completas" = function(d) filter(d, !is.na(v731), !is.na(v106), !is.na(v502), !is.na(tipo_c),
                                                        !is.na(parity3), !is.na(sex_c), !is.na(wealth_rank), !is.na(v190))
)
flow <- bind_rows(run_flow(births, steps_s0, "S0 (v1)"), run_flow(births, steps_sall, "S_all"))
# auxiliary: within step 6, how many were excluded only because the child had died
aux <- births %>% filter(midx == 1, v015 == 1, v012 >= 15, !is.na(etnia_c), etnia_c != "Extranjera",
                         !is.na(age_m_all), age_m_all <= 12) %>%
  count(year, child_dead) %>% mutate(period = period_of(year))
write_csv(flow, file.path(RES_DIR, "flow_v2.csv"))
write_csv(aux, file.path(RES_DIR, "flow_dead_children_aux.csv"))

# ---- 6. Guardar --------------------------------------------------------------------------
keep <- c("year", "caseid", "midx", "v012", "v015", "v015_l", "edadg_v1", "etnia_v1", "etnia_c",
          "age_m_v1", "age_m_all", "alive_b8", "child_dead", "tto_v1", "tto_c", "region", "area_v1",
          "educ_v1", "ocup_v1", "marital_v1", "wealth_v1", "wealth_z", "wealth_rank", "wealth_q",
          "tipo_v1", "tipo_c", "numnac_v1", "numnac_c", "sex_v1", "sex_c", "parity3", "bord",
          "v106", "v731", "v502", "v190",
          "anc_num_v1", "anc1_v1", "anc4_v1", "anc6_v1", "parto_v1", "fac_v1", "facsk_v1",
          "pn2_v1", "pn7_v1", "pn30_v1", "parto_c", "fac_c4", "fac_c4b", "facsk_c4", "facsk_c4b",
          "anc1_c7", "anc4_c7", "anc6_c7", "pn2_c", "pn7_c", "pn30_c", "pn2_c8", "pn7_c8", "pn30_c8",
          "suppsu", "supstrata", "strata_c6", "wgn", "wgn_fin")
saveRDS(births %>% filter(midx == 1) %>% select(all_of(keep)), file.path(DATA_DIR, "last_births.rds"))
message("Hecho. Flujo S0 final: ",
        paste(flow %>% filter(version == "S0 (v1)", year == "Total", step_no == 8) %>% pull(n), collapse = " / "))
