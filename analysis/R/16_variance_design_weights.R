# Paso 16: sensibilidad del diseño de varianza y de los pesos
# agrupados. El análisis principal NO cambia; se re-ejecuta el IPW principal de M2 (mismo PS, M-estimation,
# m = 5 con las imputaciones guardadas, Rubin) con diseños y pesos alternativos:
#   D0  diseño del análisis principal: una UPM por año x conglomerado; estratos por año (2016-2017
#       departamento x área; 2018-2022 estrato de la encuesta, v022).
#   D1  conglomerados panel fusionados entre años: el mismo conglomerado (v021) de 2016 y 2017, de 2018 y 2019,
#       y los compartidos por 2021 y 2022, como una sola UPM, con estratos comunes a cada par de años
#       (panel verificado en RECH0 por la auditoría de la fuente: informe endes.md, E-02; 2017-2018 y
#       2020-2021 reciclan códigos y no se fusionan).
#   D2  estratos de 2016-2017 = departamento x v022 (sede capital, resto urbano, rural), como el diseño.
#   D3  D1 + D2.
#   D4  solo UPM, sin estratos.
#   W1  pesos con población anual: cada año se desnormaliza con la población femenina de 15-49 años al
#       30 de junio de ESE año (INEI, Boletín Especial n.º 25, 2020) dividida por la suma de v005/10^6 de
#       las entrevistadas de 15-49 años de ese año (no por filas mujer x nacimiento). Diseño D0.
#       (Supuesto del analista: numerador y denominador con el mismo rango de edad, 15-49, en todos los años.)
# Además : mujeres del cuestionario reducido que quedan en el constructo alternativo de control
# posnatal materno (C8), que no preguntó el momento del control.
# Salidas: results/design_weights_sens.csv, variance_design_summary.csv, population_weights.csv,
#          maternal_check_reduced.csv, results/manuscript/tableS_design_weights_sens_m2.csv,
#          results/sessioninfo_variance_design.txt
# Comprobación: D0 con los pesos del análisis reproduce m2_mest.csv.

source(here::here("analysis", "R", "00_setup.R"))
source(here("analysis", "R", "mest_functions.R"))
source(here("analysis", "R", "m1_data.R"))
source(here("analysis", "R", "m2_helpers.R"))
set.seed(SEED)
OUT <- file.path(RES_DIR, "manuscript")
PS_M2 <- ps_m2()

lb <- load_lb(); shreg <- read_shregion(); frame <- build_frame()
dat <- add_macro(build_m1(lb, 12), shreg)
me <- read_csv(file.path(RES_DIR, "m2_mest.csv"), show_col_types = FALSE)
main <- me %>% filter(analysis == "M2 (principal)", construct == "Mantenido")

# ---- marcos alternativos ---------------------------------------------------------------------------------
extra <- map_dfr(YEARS, function(y) { w <- read_endes(y, "REC0111", c("caseid", "v022", "v012"))
  tibble(year = y, caseid = w$caseid, v022n = num(w$v022), v012 = num(w$v012)) })
frame <- frame %>% left_join(extra, by = c("year", "caseid"))
stopifnot(!anyNA(frame$v022n[frame$year %in% 2016:2017]))
panel2122 <- intersect(frame$v021[frame$year == 2021], frame$v021[frame$year == 2022])
frame <- frame %>% mutate(
  psu_x = case_when(year %in% 2016:2017 ~ paste0("P1617-", v021), year %in% 2018:2019 ~ paste0("P1819-", v021),
                    year %in% 2021:2022 & v021 %in% panel2122 ~ paste0("P2122-", v021), TRUE ~ paste0(year, "-", v021)),
  str_x = case_when(year %in% 2016:2017 ~ paste0("S1617-", region, "-", area), year %in% 2018:2019 ~ paste0("S1819-", v022_l),
                    year %in% 2021:2022 ~ paste0("S2122-", v022_l), TRUE ~ paste0(year, "-", v022_l)),
  str_c6 = if_else(year %in% 2016:2017, paste0(year, "-", region, "-", v022n), supstrata),
  str_x6 = if_else(year %in% 2016:2017, paste0("S1617-", region, "-", v022n), str_x))
nest_ok <- frame %>% group_by(psu_x) %>% summarise(k = n_distinct(str_x), k6 = n_distinct(str_x6), .groups = "drop")
stopifnot(all(nest_ok$k == 1), all(nest_ok$k6 == 1))     # cada UPM fusionada cae en un solo estrato
nest0 <- frame %>% group_by(suppsu) %>% summarise(k = n_distinct(str_c6)); stopifnot(all(nest0$k == 1))
designs <- function(fr) list(
  D0 = svydesign(ids = ~suppsu, strata = ~supstrata, weights = ~wt, data = fr),
  D1 = svydesign(ids = ~psu_x, strata = ~str_x, weights = ~wt, data = fr),
  D2 = svydesign(ids = ~suppsu, strata = ~str_c6, weights = ~wt, data = fr),
  D3 = svydesign(ids = ~psu_x, strata = ~str_x6, weights = ~wt, data = fr),
  D4 = svydesign(ids = ~suppsu, weights = ~wt, data = fr))
DLAB <- c(D0 = "Main analysis (PSU = year x cluster; strata by year)", D1 = "Panel clusters merged across years",
          D2 = "2016-2017 strata = department x v022", D3 = "Panel clusters merged + 2016-2017 strata by v022",
          D4 = "PSUs only, no strata", W1 = "Annual population weights (design as main analysis)")

# ---- población femenina 15-49 al 30 de junio (INEI, Boletín Especial n.º 25, Lib1722, cuadros por año) -----
B25 <- list(`2016` = c(1305254, 1314464, 1221277, 1140643, 1088176, 1019315, 910249),
            `2017` = c(1286891, 1350107, 1261873, 1171391, 1120511, 1039508, 927341),
            `2018` = c(1268822, 1386806, 1306842, 1205665, 1155065, 1059986, 944034),
            `2019` = c(1255903, 1414452, 1348360, 1239275, 1187023, 1080422, 961162),
            `2020` = c(1252987, 1422936, 1378603, 1268034, 1211570, 1100490, 979562),
            `2021` = c(1265724, 1402839, 1398567, 1292197, 1226189, 1121022, 999696),
            `2022` = c(1290878, 1360899, 1413468, 1314555, 1234090, 1142236, 1021007))
# verificación opcional contra el texto extraído del PDF del boletín (b25_txt en paths.local.yaml o variable
# de entorno ENDES_B25_TXT; se omite si no está disponible)
B25_TXT <- .cfg$b25_txt
b25_verified <- NA
if (file.exists(B25_TXT)) {
  tx <- readLines(B25_TXT, encoding = "UTF-8", warn = FALSE)
  fmt <- function(x) formatC(x, format = "d", big.mark = " ")
  b25_verified <- all(map_lgl(names(B25), function(y) {
    h <- grep(paste0("FEMENINA AL 30 DE JUNIO, POR GRUPO DE EDAD, SEG.*DEPARTAMENTO ", y, "$"), trimws(tx))
    tot <- tx[h[1] + grep("^\\s*Total\\s", tx[(h[1] + 1):(h[1] + 10)])[1]]
    grepl(paste(fmt(B25[[y]]), collapse = " +"), gsub(" +", " ", tot))
  }))
  if (!b25_verified) stop("Las cifras de B25 no coinciden con el texto del boletín")
}
message("Población B25 verificada contra el texto del boletín: ", b25_verified)
pop_b25 <- map_dbl(B25, sum)
pop_code <- c(`2016` = 8310107, `2017` = 8310107, `2018` = 8476682, `2019` = 8476682, `2020` = 9436445, `2021` = 9436445, `2022` = 9436445)
sw <- frame %>% filter(v012 >= 15) %>% group_by(year) %>% summarise(sum_w_15_49 = sum(wt), n_15_49 = n(), .groups = "drop")
ratio <- lb %>% filter(!is.na(wgn), wgn > 0) %>% group_by(year) %>%
  summarise(r_min = min(wgn_fin / wgn), r_max = max(wgn_fin / wgn), .groups = "drop")
stopifnot(all(abs(ratio$r_max / ratio$r_min - 1) < 1e-8))    # wgn_fin = wgn x constante del año
popw <- sw %>% left_join(ratio %>% transmute(year, r_code = r_min), by = "year") %>%
  mutate(pop_code = pop_code[as.character(year)], pop_b25_15_49 = pop_b25[as.character(year)],
         f_w1 = pop_b25_15_49 / sum_w_15_49, period = if_else(year <= 2019, "2016-2019", "2020-2022")) %>%
  group_by(period) %>% mutate(rel_code = r_code / mean(r_code), rel_w1 = f_w1 / mean(f_w1)) %>% ungroup()
write_csv(popw, file.path(RES_DIR, "population_weights.csv"))
# Se reescala a la misma suma que wgn_fin dentro del periodo (constante común: no cambia los pesos relativos,
# el PS ni el estimador de Hájek; evita la escala poblacional, que impide converger a glm.fit).
w1 <- function(d) d %>% left_join(popw %>% select(year, r_code, f_w1), by = "year") %>%
  mutate(w_new = wgn_fin / r_code * f_w1, wgn_fin = w_new * sum(wgn_fin) / sum(w_new)) %>% select(-r_code, -f_w1, -w_new)

# ---- estimación --------------------------------------------------------------------------------------------
res <- list(); dsum <- list()
for (per in c("2016-2019", "2020-2022")) {
  fr <- frame %>% filter(period == per); key <- paste(fr$year, fr$caseid)
  des <- designs(fr)
  dsum[[per]] <- tibble(period = per, design = names(des), n_psu = map_int(des, ~ length(unique(.x$cluster[[1]]))),
                        n_strata = map_int(des, ~ length(unique(.x$strata[[1]]))), df = map_dbl(des, degf))
  d <- dat %>% filter(period == per) %>% droplevels(); sets <- m2_sets(d, per)
  for (dn in names(des)) {
    message(per, " | ", dn)
    res[[paste(per, dn)]] <- run_ipw_sets(sets, PS_M2, MAIN_Y, des[[dn]], key) %>% mutate(period = per, design = dn)
  }
  message(per, " | W1")
  res[[paste(per, "W1")]] <- run_ipw_sets(map(sets, w1), PS_M2, MAIN_Y, des$D0, key) %>% mutate(period = per, design = "W1")
}
res <- bind_rows(res) %>% mutate(outcome = str_remove(outcome, "^y_"))
check_same(res %>% filter(design == "D0"), main %>% select(period, outcome, rd, rd_lo, rd_hi), "D0")
base <- res %>% filter(design == "D0") %>% select(period, outcome, rd0 = rd, se0 = se_rd)
res <- res %>% left_join(base, by = c("period", "outcome")) %>%
  mutate(se_ratio = se_rd / se0, d_rd = rd - rd0, design_label = DLAB[design])
write_csv(res %>% select(design, design_label, period, outcome, everything()), file.path(RES_DIR, "design_weights_sens.csv"))
write_csv(bind_rows(dsum), file.path(RES_DIR, "variance_design_summary.csv"))
summ <- res %>% group_by(design, design_label, period) %>%
  summarise(se_ratio_min = min(se_ratio), se_ratio_max = max(se_ratio),
            max_abs_change_rd_pp_binary = max(abs(100 * d_rd[outcome != "anc_num"])),
            max_abs_change_rd_visits = max(abs(d_rd[outcome == "anc_num"])), .groups = "drop") %>%
  left_join(bind_rows(dsum), by = c("period", "design"))
write_csv(summ %>% transmute(`Variance design or weights` = design_label, Period = period, `PSUs` = n_psu, Strata = n_strata,
                             `SE ratio vs main, range` = sprintf("%.3f to %.3f", se_ratio_min, se_ratio_max),
                             `Largest change in RD, percentage points` = sprintf("%.3f", max_abs_change_rd_pp_binary)),
          file.path(OUT, "tableS_design_weights_sens_m2.csv"))
print(as.data.frame(summ), digits = 4)

# ---- C8 en el cuestionario reducido ------------------------------------------------------
c8 <- dat %>% filter(period == "2020-2022") %>% group_by(reduced) %>%
  summarise(n = n(), across(c(y_pn2_c8, y_pn7_c8, y_pn30_c8), list(n_obs = ~ sum(!is.na(.x)), n_yes = ~ sum(.x %in% 1))), .groups = "drop")
write_csv(c8, file.path(RES_DIR, "maternal_check_reduced.csv")); print(c8)
writeLines(capture.output(sessionInfo()), file.path(RES_DIR, "sessioninfo_variance_design.txt"))
message("Hecho")
