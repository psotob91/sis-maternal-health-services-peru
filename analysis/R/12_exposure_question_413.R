# Paso 12: exposición en la entrevista frente a la pregunta 413
# («¿Durante el embarazo de (NOMBRE), Ud. estaba afiliada al Seguro Integral de Salud?», variable S413 del
# módulo REC94, unida por caseid e idx94 = midx = 1).
#   (1) Tabla cruzada seguro en la entrevista x S413 por periodo (n sin ponderar, % ponderado), muestra analítica.
#   (2) Sensibilidad con exposición concordante: SIS en la entrevista y S413 = sí, frente a sin seguro en la
#       entrevista y S413 = no. Mismo PS (M2), mismo estimador principal (IPW-ATT, M-estimation, diseño
#       completo). En 2020-2022 solo cuestionario completo (el reducido no preguntó S413), así que no hay
#       covariables faltantes y m = 1. No es una cota formal: condiciona en una medida tomada
#       tras el embarazo, y el balance es peor que en el análisis principal (sección 3).
#   (3) Balance de covariables en la submuestra concordante (SMD absoluto antes y después de ponderar).
# Salidas: results/s413_crosstab.csv, s413_by_year.csv, s413_sensitivity.csv,
#          s413_balance.csv,
#          results/manuscript/tableS_s413_crosstab_m2.csv, tableS_s413_sensitivity_m2.csv,
#          results/sessioninfo_s413.txt
# Comprobaciones: n = 13 413 y 9 855; la fila «Main analysis» y la de «Full questionnaire only» se recalculan
# y deben reproducir m2_mest.csv (M2 principal y Sens. a).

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

# ---- S413 (REC94), último nacimiento ------------------------------------------------------------
s413 <- map_dfr(YEARS, function(y) {
  s <- read_endes(y, "REC94", c("caseid", "idx94", "s413"))
  tibble(year = y, caseid = s$caseid, idx94 = num(s$idx94), s413 = num(s$s413))
}) %>% filter(idx94 == 1) %>% select(-idx94)
stopifnot(!anyDuplicated(s413[c("year", "caseid")]))
codes <- s413 %>% semi_join(dat, by = c("year", "caseid")) %>% count(year, s413)
message("Códigos de S413 en la muestra analítica:"); print(codes, n = 50)
stopifnot(all(codes$s413 %in% c(0, 1, NA)))   # solo sí/no; el faltante debe ser el cuestionario reducido
dat <- dat %>% left_join(s413, by = c("year", "caseid")) %>%
  mutate(s413_cat = case_when(s413 == 1 ~ "Yes", s413 == 0 ~ "No", reduced ~ "Not asked (reduced questionnaire)",
                              TRUE ~ "Missing (full questionnaire)"),
         s413_cat = factor(s413_cat, c("Yes", "No", "Not asked (reduced questionnaire)", "Missing (full questionnaire)")),
         group = factor(if_else(tto == 1, "SIS only", "Uninsured"), c("SIS only", "Uninsured")))
stopifnot(nrow(dat) == 13413 + 9855, all(is.na(dat$s413) == dat$reduced))

# ---- (1) tabla cruzada ----------------------------------------------------------------------------
xt <- dat %>% group_by(period, group, s413_cat, .drop = FALSE) %>%
  summarise(n = n(), w = sum(wgn_fin), .groups = "drop") %>%
  group_by(period, group) %>%
  mutate(n_group = sum(n), pct_unweighted = 100 * n / sum(n), pct_weighted = 100 * w / sum(w),
         pct_weighted_among_asked = if_else(s413_cat %in% c("Yes", "No"),
                                            100 * w / sum(w[s413_cat %in% c("Yes", "No")]), NA_real_)) %>%
  ungroup() %>% select(-w)
chk <- xt %>% group_by(period) %>% summarise(n = sum(n))
stopifnot(chk$n == c(13413, 9855))
write_csv(xt, file.path(RES_DIR, "s413_crosstab.csv"))
xt_ms <- xt %>% filter(n_group > 0, !(s413_cat == "Missing (full questionnaire)" & n == 0),
                       !(s413_cat == "Not asked (reduced questionnaire)" & period == "2016-2019")) %>%
  transmute(Period = period, `Insurance at interview` = group, `Affiliated with SIS during the pregnancy (Q413)` = s413_cat,
            `n` = n, `Weighted %` = sprintf("%.1f", pct_weighted),
            `Weighted % among women asked Q413` = if_else(is.na(pct_weighted_among_asked), "",
                                                          sprintf("%.1f", pct_weighted_among_asked)))
write_csv(xt_ms, file.path(OUT, "tableS_s413_crosstab_m2.csv"))
by_year <- dat %>% group_by(year, group) %>%
  summarise(n = n(), n_asked = sum(!is.na(s413)), n_s413_yes = sum(s413 %in% 1),
            pct_yes_unweighted_among_asked = 100 * n_s413_yes / n_asked,
            pct_yes_weighted_among_asked = 100 * sum(wgn_fin * (s413 %in% 1)) / sum(wgn_fin * !is.na(s413)), .groups = "drop")
write_csv(by_year, file.path(RES_DIR, "s413_by_year.csv"))

# ---- (2) sensibilidad con exposición concordante ---------------------------------------------------
me <- read_csv(file.path(RES_DIR, "m2_mest.csv"), show_col_types = FALSE)
res <- list()
for (per in c("2016-2019", "2020-2022")) {
  pd <- period_design(frame, per)
  d <- dat %>% filter(period == per) %>% droplevels()
  sets_main <- m2_sets(d, per)
  specs <- list(
    "Main analysis (exposure at interview)" = sets_main,
    "Full questionnaire only (exposure at interview)" = list(d %>% filter(!reduced) %>% droplevels()),
    "Concordant exposure (interview and Q413)" = list(d %>% filter((tto == 1 & s413 %in% 1) | (tto == 0 & s413 %in% 0)) %>% droplevels()))
  if (per == "2016-2019") specs[[2]] <- NULL   # sin cuestionario reducido: idéntica al principal
  for (nm in names(specs)) {
    message(per, " | ", nm)
    res[[paste(per, nm)]] <- run_ipw_sets(specs[[nm]], PS_M2, MAIN_Y, pd$des, pd$key) %>% mutate(period = per, analysis = nm)
  }
}
res <- bind_rows(res) %>% mutate(outcome = str_remove(outcome, "^y_"))
# comprobaciones de reproducción
check_same(res %>% filter(analysis == "Main analysis (exposure at interview)"),
           me %>% filter(analysis == "M2 (principal)", construct == "Mantenido") %>% select(period, outcome, rd, rd_lo, rd_hi),
           "principal")
check_same(res %>% filter(analysis == "Full questionnaire only (exposure at interview)"),
           me %>% filter(analysis == "Sens. a: excluye cuestionario reducido", period == "2020-2022") %>% select(period, outcome, rd, rd_lo, rd_hi),
           "cuestionario completo (= Sens. a)")
stopifnot(res$n[res$analysis == "Concordant exposure (interview and Q413)" & res$period == "2016-2019"][1] ==
            sum(dat$period == "2016-2019" & ((dat$tto == 1 & dat$s413 %in% 1) | (dat$tto == 0 & dat$s413 %in% 0))))
write_csv(res %>% select(analysis, period, outcome, everything()), file.path(RES_DIR, "s413_sensitivity.csv"))

sens_ms <- res %>% mutate(outcome = factor(outcome, OUT_ORDER)) %>% arrange(period, outcome, analysis) %>%
  transmute(Period = period, Outcome = OUT_LAB[as.character(outcome)], Analysis = analysis,
            `n (SIS only / uninsured)` = sprintf("%d / %d", n_tratados, n_controles),
            `Effective sample size, uninsured` = round(ess_controles),
            `RD (95% CI)` = fmt_ci(as.character(outcome), rd, rd_lo, rd_hi, 1))
write_csv(sens_ms, file.path(OUT, "tableS_s413_sensitivity_m2.csv"))
print(as.data.frame(sens_ms), right = FALSE)
# ---- (3) balance de covariables del PS: análisis principal y exposición concordante ----------------
# Misma definición de SMD que 06_propensity_score_specification.R (desviación estándar de las afiliadas), covariables del PS.
wm <- function(x, w) sum(w * x) / sum(w)
smd_tab <- function(X, t, w) apply(X, 2, function(x) {
  m1 <- wm(x[t == 1], w[t == 1]); m0 <- wm(x[t == 0], w[t == 0])
  s1 <- sqrt(wm((x[t == 1] - m1)^2, w[t == 1])); if (is.na(s1) || s1 == 0) NA_real_ else (m1 - m0) / s1 })
bal_one <- function(dd) {
  fs <- c("region", "area", "macro", "educ", "ocup", "etnia", "marital", "yearf", "ch_tipo_nac", "parity3", "ch_sex")
  X <- model.matrix(PS_M2, data = dd); q <- qr(X); X <- X[, sort(q$pivot[seq_len(q$rank)]), drop = FALSE]
  e <- as.vector(expit(X %*% fit_ps(X, dd$tto, dd$wgn_fin)))
  w <- dd$wgn_fin * if_else(dd$tto == 1, 1, e / (1 - e))
  B <- model.matrix(~ edad + wealth_rank + region + area + macro + educ + ocup + etnia + marital + yearf +
                      ch_tipo_nac + parity3 + ch_sex, data = dd,
                    contrasts.arg = lapply(dd[, fs], contrasts, contrasts = FALSE))[, -1]
  s <- smd_tab(B, dd$tto, w)
  tibble(covariate = names(s), smd_before = smd_tab(B, dd$tto, dd$wgn_fin), smd_after = s,
         ess_controls = sum(w[dd$tto == 0])^2 / sum(w[dd$tto == 0]^2))
}
bal <- map_dfr(c("2016-2019", "2020-2022"), function(per) {
  d <- dat %>% filter(period == per, !reduced)
  bind_rows(
    bal_one(droplevels(d)) %>% mutate(analysis = "Full questionnaire (exposure at interview)"),
    bal_one(droplevels(d %>% filter((tto == 1 & s413 %in% 1) | (tto == 0 & s413 %in% 0)))) %>%
      mutate(analysis = "Concordant exposure (interview and Q413)")) %>% mutate(period = per)
})
ess_chk <- res %>% filter(analysis == "Concordant exposure (interview and Q413)") %>% distinct(period, ess_controles)
bal_ess <- bal %>% filter(analysis == "Concordant exposure (interview and Q413)") %>% distinct(period, ess_controls)
stopifnot(nrow(ess_chk) == 2, max(abs(bal_ess$ess_controls - ess_chk$ess_controles[match(bal_ess$period, ess_chk$period)])) < 1e-4)
write_csv(bal %>% select(period, analysis, covariate, smd_before, smd_after), file.path(RES_DIR, "s413_balance.csv"))
print(bal %>% group_by(period, analysis) %>%
        summarise(max_after = max(abs(smd_after), na.rm = TRUE), worst = covariate[which.max(abs(smd_after))],
                  n_over_0.1 = sum(abs(smd_after) >= 0.1, na.rm = TRUE), .groups = "drop"))
writeLines(capture.output(sessionInfo()), file.path(RES_DIR, "sessioninfo_s413.txt"))
message("Hecho")
