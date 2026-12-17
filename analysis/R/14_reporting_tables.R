# Paso 14: salidas listas para reportar,
# calculadas casi todas sobre resultados ya guardados (m2_mest.csv, m1_mest.csv, m2_rules.csv,
# m1_rules.csv, m2_prognostic_smd.csv, manuscript/numbers_m2.csv, table1_m2_long.csv). Nada se re-estima
# salvo dos cifras descriptivas nuevas: la diferencia cruda (sin ajustar) con IC de diseño y la fecha de
# nacimiento del índice en 2020-2022.
#   - AIPW con modelo de desenlace completo (ML) y EPV de M2; comparación M1 y M2 (diferencias de RD y
#          clasificación R1-R3 con cada modelo).
#   - Balance del puntaje pronóstico tras ponderar; diferencia cruda frente a ajustada (y si cambia el signo);
#          tamaño efectivo y peso ATT máximo; perfil de las mujeres sin seguro (Tabla 1).
#   - Diferencia de RD entre periodos (2020-2022 menos 2016-2019) con IC 95 %, periodos como muestras
#          independientes: EE = raíz(EE1^2 + EE2^2), aproximación normal (gl > 8 000 en ambos periodos).
#          Nacimientos índice de 2020-2022 anteriores a diciembre de 2019 (CMC b3 = v008 - edad en meses <= 1439).
#   - Sensibilidad hijos <= 24 meses frente al principal, los 10 desenlaces, los dos periodos.
# Salidas: results/aipw_full_m2.csv, m1_vs_m2.csv, prognostic_balance_m2.csv,
#          crude_vs_adjusted_m2.csv, uninsured_profile_m2.csv, period_contrast_m2.csv,
#          index_births_before_dec2019.csv, age24_m2.csv; results/manuscript/tableS_*_m2.csv
#          equivalentes; results/sessioninfo_reporting.txt

source(here::here("analysis", "R", "00_setup.R"))
source(here("analysis", "R", "mest_functions.R"))
source(here("analysis", "R", "m1_data.R"))
source(here("analysis", "R", "m2_helpers.R"))
set.seed(SEED)
OUT <- file.path(RES_DIR, "manuscript")
ord <- function(d) d %>% mutate(outcome = factor(outcome, OUT_ORDER)) %>% arrange(period, outcome) %>% mutate(outcome = as.character(outcome))

me <- read_csv(file.path(RES_DIR, "m2_mest.csv"), show_col_types = FALSE)
main <- me %>% filter(analysis == "M2 (principal)", construct == "Mantenido")
stopifnot(nrow(main) == 20, all(main$n[main$period == "2016-2019"] == 13413), all(main$n[main$period == "2020-2022"] == 9855))
psmd <- read_csv(file.path(RES_DIR, "m2_prognostic_smd.csv"), show_col_types = FALSE)

# ==== AIPW con modelo de desenlace completo; modelos sin región natural (M1) y principal (M2) ==========================================================================================
aipw <- me %>% filter(analysis == "Sens. AIPW completo", construct == "Mantenido") %>%
  select(period, outcome, rd_aipw = rd, lo_aipw = rd_lo, hi_aipw = rd_hi, converged = all_converged) %>%
  left_join(main %>% select(period, outcome, rd_ipw = rd, lo_ipw = rd_lo, hi_ipw = rd_hi), by = c("period", "outcome")) %>%
  left_join(psmd %>% filter(prognostic_model == "AIPW completo") %>% select(period, outcome, epv_full_model = epv), by = c("period", "outcome")) %>%
  mutate(ci_includes_0 = lo_aipw <= 0 & hi_aipw >= 0) %>% ord()
write_csv(aipw, file.path(RES_DIR, "aipw_full_m2.csv"))
write_csv(aipw %>% transmute(Period = period, Outcome = OUT_LAB[outcome],
                             `Weighting (main), RD (95% CI)` = fmt_ci(outcome, rd_ipw, lo_ipw, hi_ipw, 1),
                             `Doubly robust (AIPW, full outcome model), RD (95% CI)` = fmt_ci(outcome, rd_aipw, lo_aipw, hi_aipw, 1),
                             `Events per parameter, outcome model (uninsured)` = if_else(is.na(epv_full_model), "", sprintf("%.1f", epv_full_model))),
          file.path(OUT, "tableS_aipw_full_m2.csv"))

m1 <- read_csv(file.path(RES_DIR, "m1_mest.csv"), show_col_types = FALSE) %>%
  filter(startsWith(analysis, "M1"), construct == "Mantenido") %>% select(period, outcome, rd_m1 = rd, lo_m1 = rd_lo, hi_m1 = rd_hi)
r_m1 <- read_csv(file.path(RES_DIR, "m1_rules.csv"), show_col_types = FALSE) %>% transmute(period, outcome, rule_m1 = rule)
r_m2 <- read_csv(file.path(RES_DIR, "m2_rules.csv"), show_col_types = FALSE) %>% transmute(period, outcome, rule_m2 = rule)
m1m2 <- main %>% select(period, outcome, rd_m2 = rd, lo_m2 = rd_lo, hi_m2 = rd_hi) %>% left_join(m1, by = c("period", "outcome")) %>%
  left_join(r_m1, by = c("period", "outcome")) %>% left_join(r_m2, by = c("period", "outcome")) %>%
  mutate(m1_minus_m2 = rd_m1 - rd_m2, rule_changed = rule_m1 != rule_m2) %>% ord()
stopifnot(!anyNA(m1m2$rd_m1), !anyNA(m1m2$rule_m1), !anyNA(m1m2$rule_m2))
write_csv(m1m2, file.path(RES_DIR, "m1_vs_m2.csv"))
write_csv(m1m2 %>% transmute(Period = period, Outcome = OUT_LAB[outcome],
                             `Model without natural region, RD (95% CI)` = fmt_ci(outcome, rd_m1, lo_m1, hi_m1, 1),
                             `Main analysis, RD (95% CI)` = fmt_ci(outcome, rd_m2, lo_m2, hi_m2, 1),
                             `Without natural region minus main` = sprintf("%+.2f", k_scale(outcome) * m1_minus_m2),
                             `Robustness rule, without natural region` = rule_m1, `Robustness rule, main analysis` = rule_m2),
          file.path(OUT, "tableS_without_region_vs_main_m2.csv"))
message("M1 - M2 (pp; visitas en anc_num): ", paste(round(range(k_scale(m1m2$outcome) * m1m2$m1_minus_m2), 3), collapse = " a "),
        " | binarios: ", paste(round(range(100 * m1m2$m1_minus_m2[m1m2$outcome != "anc_num"]), 3), collapse = " a "),
        " | reglas cambiadas: ", sum(m1m2$rule_changed))

# ==== Balance pronóstico; sin ajustar y ajustado ==========================================================================================
prog <- psmd %>% select(period, outcome, prognostic_model, smd_after_ipw = smd_ipw_weights, epv) %>%
  mutate(prognostic_model = recode(prognostic_model, "AIPW parsimonioso" = "Parsimonious outcome model",
                                   "AIPW completo + Firth" = "Full outcome model, Firth's correction",
                                   "AIPW completo" = "Full outcome model, maximum likelihood")) %>% ord()
write_csv(prog, file.path(RES_DIR, "prognostic_balance_m2.csv"))
write_csv(prog %>% filter(outcome != "anc_num") %>%
            transmute(Period = period, Outcome = OUT_LAB[outcome], model = prognostic_model, v = sprintf("%.3f", smd_after_ipw)) %>%
            pivot_wider(names_from = model, values_from = v) %>%
            select(Period, Outcome, `Parsimonious outcome model`, `Full outcome model, Firth's correction`, `Full outcome model, maximum likelihood`),
          file.path(OUT, "tableS_prognostic_balance_m2.csv"))

# Diferencia cruda (sin ajustar) con varianza de diseño: mismo estimador con un PS solo con intercepto
# (mu0 = media ponderada de las sin seguro). No requiere covariables, así que no usa imputaciones.
lb <- load_lb(); frame <- build_frame()
dat <- build_m1(lb, 12)
crude <- map_dfr(c("2016-2019", "2020-2022"), function(per) {
  pd <- period_design(frame, per); d <- dat %>% filter(period == per)
  run_ipw_sets(list(d), tto ~ 1, MAIN_Y, pd$des, pd$key) %>% mutate(period = per)
}) %>% mutate(outcome = str_remove(outcome, "^y_"))
cva <- crude %>% select(period, outcome, n, pct_uninsured = mu0, pct_sis = mu1, rd_crude = rd, lo_crude = rd_lo, hi_crude = rd_hi) %>%
  left_join(main %>% select(period, outcome, mu0_adj = mu0, rd_adj = rd, lo_adj = rd_lo, hi_adj = rd_hi), by = c("period", "outcome")) %>%
  mutate(sign_reversed = sign(rd_crude) != sign(rd_adj)) %>% ord()
# comprobación: las proporciones crudas deben coincidir con la Tabla S1 publicada (% ponderado)
s1 <- read_csv(file.path(OUT, "tableS1_outcomes_m2.csv"), show_col_types = FALSE)
s1_fac <- s1 %>% filter(outcome == "Institutional delivery (facility + skilled personnel; INEI definition)") %>%
  transmute(period, group, pct = as.numeric(`weighted % or mean (SD)`))
chk <- cva %>% filter(outcome == "facsk") %>% select(period, pct_sis, pct_uninsured)
stopifnot(all(abs(100 * chk$pct_sis - s1_fac$pct[s1_fac$group == "SIS only"]) < 0.0501),
          all(abs(100 * chk$pct_uninsured - s1_fac$pct[s1_fac$group == "Uninsured"]) < 0.0501))
write_csv(cva, file.path(RES_DIR, "crude_vs_adjusted_m2.csv"))
write_csv(cva %>% transmute(Period = period, Outcome = OUT_LAB[outcome],
                            `SIS only, weighted % (mean)` = sprintf("%.1f", k_scale(outcome) * pct_sis),
                            `Uninsured, weighted % (mean)` = sprintf("%.1f", k_scale(outcome) * pct_uninsured),
                            `Unadjusted RD (95% CI)` = fmt_ci(outcome, rd_crude, lo_crude, hi_crude, 1),
                            `Weighted RD, main analysis (95% CI)` = fmt_ci(outcome, rd_adj, lo_adj, hi_adj, 1),
                            `Sign reversed by adjustment` = if_else(sign_reversed, "Yes", "No")),
          file.path(OUT, "tableS_crude_vs_adjusted_m2.csv"))
# perfil de las sin seguro (Tabla 1 publicada) y dependencia del modelo
t1 <- read_csv(file.path(OUT, "table1_m2_long.csv"), show_col_types = FALSE)
prof <- t1 %>% filter((variable == "Wealth quintile (INEI, survey-specific)" & level %in% c("Q1 (poorest)", "Q5 (richest)")) |
                        (variable == "Education" & level == "Higher") | (variable == "Area of residence" & level == "Urban") |
                        (variable == "Natural region (ENDES)" & level == "Metropolitan Lima") |
                        (variable == "Mother tongue" & level == "Spanish") | variable == "N") %>%
  select(period, group, variable, level, n_unweighted, weighted_pct_or_mean)
nm <- read_csv(file.path(OUT, "numbers_m2.csv"), show_col_types = FALSE) %>%
  filter(quantity %in% c("ess_controls_mean", "max_att_weight_odds", "max_control_weight_relative_to_mean", "pct_sis_weighted")) %>%
  transmute(period, group = "Uninsured", variable = quantity, level = "", n_unweighted = NA_real_, weighted_pct_or_mean = as.numeric(value))
write_csv(bind_rows(prof, nm), file.path(RES_DIR, "uninsured_profile_m2.csv"))

# ==== Diferencia entre periodos ==========================================================================================
pc <- main %>% select(period, outcome, rd, se_mest) %>%
  pivot_wider(names_from = period, values_from = c(rd, se_mest)) %>%
  mutate(diff = `rd_2020-2022` - `rd_2016-2019`, se_diff = sqrt(`se_mest_2020-2022`^2 + `se_mest_2016-2019`^2),
         lo = diff - qnorm(.975) * se_diff, hi = diff + qnorm(.975) * se_diff, p = 2 * pnorm(-abs(diff / se_diff)),
         ci_includes_0 = lo <= 0 & hi >= 0) %>%
  mutate(period = "diff") %>% ord() %>% select(-period)
stopifnot(min(main$df) > 8000)
write_csv(pc, file.path(RES_DIR, "period_contrast_m2.csv"))
write_csv(pc %>% transmute(Outcome = OUT_LAB[outcome],
                           `RD 2016-2019` = sprintf("%.1f", k_scale(outcome) * `rd_2016-2019`),
                           `RD 2020-2022` = sprintf("%.1f", k_scale(outcome) * `rd_2020-2022`),
                           `Difference, 2020-2022 minus 2016-2019 (95% CI)` = fmt_ci(outcome, diff, lo, hi, 1),
                           p = sprintf("%.2f", p)),
          file.path(OUT, "tableS_period_contrast_m2.csv"))
message("diferencias (pp, binarios) ", paste(round(range(100 * pc$diff[pc$outcome != "anc_num"]), 2), collapse = " a "),
        "; n.º de visitas ", round(pc$diff[pc$outcome == "anc_num"], 2), "; IC que incluyen 0: ", sum(pc$ci_includes_0), " de ", nrow(pc))
# nacimientos índice anteriores a diciembre de 2019 (CMC 1440 = diciembre de 2019)
v8 <- map_dfr(2020:2022, function(y) { w <- read_endes(y, "REC0111", c("caseid", "v008")); tibble(year = y, caseid = w$caseid, v008 = num(w$v008)) })
bb <- dat %>% filter(period == "2020-2022") %>% left_join(v8, by = c("year", "caseid")) %>% mutate(b3 = v008 - age_m, before_dec2019 = b3 <= 1439)
stopifnot(nrow(bb) == 9855, !anyNA(bb$b3))
bt <- bb %>% group_by(group = if_else(tto == 1, "SIS only", "Uninsured")) %>%
  summarise(n = n(), n_born_before_dec2019 = sum(before_dec2019), pct_unweighted = 100 * mean(before_dec2019),
            pct_weighted = 100 * sum(wgn_fin * before_dec2019) / sum(wgn_fin), .groups = "drop") %>%
  bind_rows(bb %>% summarise(group = "All", n = n(), n_born_before_dec2019 = sum(before_dec2019), pct_unweighted = 100 * mean(before_dec2019),
                             pct_weighted = 100 * sum(wgn_fin * before_dec2019) / sum(wgn_fin)))
write_csv(bt, file.path(RES_DIR, "index_births_before_dec2019.csv")); print(bt)

# ==== Hijos de hasta 24 meses ==========================================================================================
a24 <- me %>% filter(analysis == "Sens. hijos <= 24 meses", construct == "Mantenido") %>%
  select(period, outcome, n_24 = n, rd_24 = rd, lo_24 = rd_lo, hi_24 = rd_hi) %>%
  left_join(main %>% select(period, outcome, n_12 = n, rd_12 = rd, lo_12 = rd_lo, hi_12 = rd_hi), by = c("period", "outcome")) %>%
  mutate(change = rd_24 - rd_12, pct_change = 100 * change / rd_12) %>% ord()
write_csv(a24, file.path(RES_DIR, "age24_m2.csv"))
write_csv(a24 %>% transmute(Period = period, Outcome = OUT_LAB[outcome],
                            `Children <=12 months (main), RD (95% CI)` = fmt_ci(outcome, rd_12, lo_12, hi_12, 1),
                            `Children <=24 months, RD (95% CI)` = fmt_ci(outcome, rd_24, lo_24, hi_24, 1),
                            `Relative change, %` = sprintf("%+.0f", pct_change), `n (<=12 / <=24 months)` = sprintf("%d / %d", n_12, n_24)),
          file.path(OUT, "tableS_age24_m2.csv"))
print(as.data.frame(a24 %>% mutate(across(c(rd_12, rd_24, lo_24, hi_24, change), ~ round(k_scale(outcome) * .x, 2)), pct_change = round(pct_change)) %>%
                      select(period, outcome, rd_12, rd_24, lo_24, hi_24, change, pct_change)))
writeLines(capture.output(sessionInfo()), file.path(RES_DIR, "sessioninfo_reporting.txt"))
message("Hecho")
