# Paso 13: quiénes son las mujeres sin seguro.
#   (1) Tabla descriptiva por grupo de seguro y periodo: nacionalidad (QH25A del cuestionario del hogar,
#       RECH1, unida por hogar y n.º de línea; preguntada desde 2018) y lugar del parto del último
#       nacimiento (m15, REC41, por código numérico). n sin ponderar y % ponderado (wgn_fin).
#   (2) Sensibilidad de restricción en 2020-2022: excluye a las mujeres no peruanas y re-estima con el
#       estimador principal (IPW-ATT M2, M-estimation, m = 5 con las imputaciones guardadas de
#       07_main_analysis.R; la restricción se aplica después de imputar, en la muestra completa). En
#       2016-2019 no es factible (2016-2017 sin pregunta; 2018 con QH25A en blanco en parte de la muestra).
#   (3) Los partos en EsSalud o FF.AA./PNP solo se describen: el lugar del parto es un desenlace.
#   (4) Apoyo al texto: nacionalidad de las mujeres excluidas por lengua materna extranjera (2018-2022).
# Categorías de m15 (supuesto del analista, códigos verificados en code_tabs.csv, iguales 2016-2022):
#   MINSA o gobierno regional = 21, 24, 25; EsSalud = 22, 26; FF.AA./PNP = 23; privado = 31, 32;
#   domicilio u otro = 11, 12, 27 (municipal), 41 (ONG), 42 (iglesia), 96.
# Salidas: results/nationality_place.csv, nationality_by_year.csv, excl_foreign_sens.csv,
#          foreign_tongue_excluded.csv, results/manuscript/tableS_nationality_place_m2.csv,
#          tableS_excl_nonperuvian_m2.csv, results/sessioninfo_nationality.txt

source(here::here("analysis", "R", "00_setup.R"))
source(here("analysis", "R", "mest_functions.R"))
source(here("analysis", "R", "m1_data.R"))
source(here("analysis", "R", "m2_helpers.R"))
set.seed(SEED)
OUT <- file.path(RES_DIR, "manuscript")
PS_M2 <- ps_m2()

lb <- load_lb(); shreg <- read_shregion(); frame <- build_frame()
dat <- add_macro(build_m1(lb, 12), shreg)
stopifnot(sum(dat$period == "2016-2019") == 13413, sum(dat$period == "2020-2022") == 9855)

# ---- nacionalidad (RECH1, 2018-2022) ---------------------------------------------------------------
nat <- map_dfr(2018:2022, function(y) {
  h <- read_endes(y, "RECH1", c("hhid", "hvidx", "qh25a"))
  v <- if (inherits(h$qh25a, "haven_labelled")) lab(h$qh25a) else as.character(h$qh25a)
  tibble(year = y, hh = trimws(h$hhid), line = num(h$hvidx), nat_raw = toupper(trimws(v)))
}) %>% distinct(year, hh, line, .keep_all = TRUE)
message("Valores de QH25A más frecuentes:"); print(nat %>% count(nat_raw, sort = TRUE) %>% head(12))
add_nat <- function(d) d %>%
  mutate(hh = trimws(substr(caseid, 1, nchar(caseid) - 3)), line = as.numeric(substr(caseid, nchar(caseid) - 2, nchar(caseid)))) %>%
  left_join(nat, by = c("year", "hh", "line")) %>%
  mutate(nationality = case_when(year <= 2017 ~ "Not asked (2016-2017)",
                                 is.na(nat_raw) | nat_raw == "" ~ "Not recorded",
                                 grepl("PERU", nat_raw) ~ "Peruvian", TRUE ~ "Non-Peruvian"),
         nationality = factor(nationality, c("Peruvian", "Non-Peruvian", "Not recorded", "Not asked (2016-2017)"))) %>%
  select(-hh, -line)

# ---- lugar del parto (m15) ---------------------------------------------------------------------------
m15 <- map_dfr(YEARS, function(y) { m <- read_endes(y, "REC41", c("caseid", "midx", "m15"))
  tibble(year = y, caseid = m$caseid, midx = num(m$midx), m15 = num(m$m15)) }) %>% filter(midx == 1) %>% select(-midx)
stopifnot(!anyDuplicated(m15[c("year", "caseid")]))
PLACE_LEV <- c("MINSA or regional government", "EsSalud (social security)", "Armed Forces or Police",
               "Private", "Home or other", "Missing")
dat <- dat %>% left_join(m15, by = c("year", "caseid")) %>% add_nat() %>%
  mutate(place = case_when(m15 %in% c(21, 24, 25) ~ PLACE_LEV[1], m15 %in% c(22, 26) ~ PLACE_LEV[2], m15 == 23 ~ PLACE_LEV[3],
                           m15 %in% c(31, 32) ~ PLACE_LEV[4], m15 %in% c(11, 12, 27, 41, 42, 96) ~ PLACE_LEV[5], TRUE ~ PLACE_LEV[6]),
         place = factor(place, PLACE_LEV),
         group = factor(if_else(tto == 1, "SIS only", "Uninsured"), c("SIS only", "Uninsured")))
stopifnot(nrow(dat) == 13413 + 9855)
message("m15 sin categoría:"); print(dat %>% filter(place == "Missing") %>% count(period, m15))

# ---- (1) tabla descriptiva --------------------------------------------------------------------------
desc <- function(v, lbl) dat %>% group_by(period, group, level = .data[[v]], .drop = FALSE) %>%
  summarise(n = n(), w = sum(wgn_fin), .groups = "drop") %>% group_by(period, group) %>%
  mutate(n_group = sum(n), pct_weighted = 100 * w / sum(w)) %>% ungroup() %>% mutate(variable = lbl) %>% select(-w)
tab <- bind_rows(desc("nationality", "Nationality (household questionnaire, from 2018)"),
                 desc("place", "Place of delivery of the most recent birth"))
stopifnot(all((tab %>% group_by(variable, period) %>% summarise(n = sum(n)))$n %in% c(13413, 9855)))
# % no peruanas entre las mujeres con nacionalidad registrada
nat_known <- dat %>% filter(nationality %in% c("Peruvian", "Non-Peruvian")) %>% group_by(period, group) %>%
  summarise(n_known = n(), n_nonperuvian = sum(nationality == "Non-Peruvian"),
            pct_nonperuvian_weighted_among_known = 100 * sum(wgn_fin * (nationality == "Non-Peruvian")) / sum(wgn_fin), .groups = "drop")
write_csv(tab %>% left_join(nat_known, by = c("period", "group")), file.path(RES_DIR, "nationality_place.csv"))
write_csv(dat %>% group_by(year, group, nationality) %>% summarise(n = n(), .groups = "drop") %>%
            pivot_wider(names_from = nationality, values_from = n, values_fill = 0), file.path(RES_DIR, "nationality_by_year.csv"))
tab_ms <- tab %>% filter(!(n == 0 & level %in% c("Not recorded", "Not asked (2016-2017)", "Missing"))) %>%
  transmute(Variable = variable, Category = level, Period = period, Group = group, n, `Weighted %` = sprintf("%.1f", pct_weighted)) %>%
  pivot_wider(names_from = c(Period, Group), values_from = c(n, `Weighted %`), names_glue = "{Period} {Group}: {.value}", values_fill = list(n = 0, `Weighted %` = "0.0"))
tab_ms <- tab_ms[, c("Variable", "Category", as.vector(outer(c("n", "Weighted %"), c("2016-2019 SIS only", "2016-2019 Uninsured", "2020-2022 SIS only", "2020-2022 Uninsured"),
                                                           function(a, b) paste0(b, ": ", a))))]
write_csv(tab_ms, file.path(OUT, "tableS_nationality_place_m2.csv"))
print(as.data.frame(tab_ms), right = FALSE)

# ---- (2) sensibilidad: excluye no peruanas, 2020-2022 --------------------------------------------------
me <- read_csv(file.path(RES_DIR, "m2_mest.csv"), show_col_types = FALSE)
per <- "2020-2022"
pd <- period_design(frame, per)
d <- dat %>% filter(period == per) %>% droplevels()
stopifnot(!any(d$nationality %in% c("Not recorded", "Not asked (2016-2017)")))
sets <- m2_sets(d, per)
sens <- bind_rows(
  run_ipw_sets(sets, PS_M2, MAIN_Y, pd$des, pd$key) %>% mutate(analysis = "Main analysis"),
  run_ipw_sets(map(sets, ~ .x %>% filter(nationality == "Peruvian") %>% droplevels()), PS_M2, MAIN_Y, pd$des, pd$key) %>%
    mutate(analysis = "Non-Peruvian women excluded")) %>%
  mutate(period = per, outcome = str_remove(outcome, "^y_"))
check_same(sens %>% filter(analysis == "Main analysis"),
           me %>% filter(analysis == "M2 (principal)", construct == "Mantenido", period == per) %>% select(period, outcome, rd, rd_lo, rd_hi),
           "principal 2020-2022")
stopifnot(sens$n[sens$analysis == "Non-Peruvian women excluded"][1] == sum(d$nationality == "Peruvian"))
sens <- sens %>% group_by(outcome) %>% mutate(diff_vs_main = rd - rd[analysis == "Main analysis"]) %>% ungroup()
write_csv(sens %>% select(analysis, period, outcome, everything()), file.path(RES_DIR, "excl_foreign_sens.csv"))
sens_ms <- sens %>% mutate(outcome = factor(outcome, OUT_ORDER)) %>% arrange(outcome, analysis) %>%
  transmute(Period = period, Outcome = OUT_LAB[as.character(outcome)], Analysis = analysis,
            `n (SIS only / uninsured)` = sprintf("%d / %d", n_tratados, n_controles),
            `RD (95% CI)` = fmt_ci(as.character(outcome), rd, rd_lo, rd_hi, 1),
            `Change vs main` = if_else(analysis == "Main analysis", "", sprintf("%+.2f", k_scale(as.character(outcome)) * diff_vs_main)))
write_csv(sens_ms, file.path(OUT, "tableS_excl_nonperuvian_m2.csv"))
print(as.data.frame(sens_ms), right = FALSE)

# ---- (4) excluidas por lengua materna extranjera (paso 5 del flujo), con nacionalidad desde 2018 ---------
ex <- lb %>% filter(midx == 1, v015 == 1, v012 >= 15, etnia_c %in% "Extranjera") %>% select(year, caseid, period) %>% add_nat()
ex_tab <- ex %>% count(period, nationality, .drop = FALSE)
message("Excluidas por lengua extranjera: ", paste(ex %>% count(period) %>% pull(n), collapse = " / "), " (flujo: 89 / 79)")
stopifnot(identical(as.integer(ex %>% count(period) %>% pull(n)), c(89L, 79L)))
write_csv(ex_tab, file.path(RES_DIR, "foreign_tongue_excluded.csv"))
print(ex_tab)
writeLines(capture.output(sessionInfo()), file.path(RES_DIR, "sessioninfo_nationality.txt"))
message("Hecho")
