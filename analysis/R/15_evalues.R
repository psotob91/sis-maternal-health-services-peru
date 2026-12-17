# Paso 15: E-values en dos escalas.
# El E-value publicado (Tabla S4) usa la razón de riesgos del USO del servicio, RR = mu1 / mu0. Con prevalencias
# de 85-99 % ese RR está acotado y el E-value queda cerca de 1. Aquí se añade el E-value sobre el riesgo de NO
# recibir la atención, RR_no = (1 - mu1) / (1 - mu0), con su límite de confianza. Ambos salen de las mismas
# medias potenciales: se re-ejecuta el IPW principal de M2 (mismo PS, M-estimation, diseño completo, m = 5 con
# las imputaciones guardadas, Rubin sobre la escala log) y el IC del RR de no uso usa el método delta sobre la
# misma matriz de varianza de diseño de (mu1, mu0). E-value: VanderWeele y Ding (2017), evalue_rr() de
# mest_functions.R (para RR < 1 invierte el RR y usa el límite superior).
# El número de visitas (recuento) no tiene escala de no uso: queda sin E-value de no uso.
# Comprobación: RD, IC y E-values de la escala de uso deben reproducir m2_mest.csv.
# Salidas: results/evalues_m2.csv, results/manuscript/tableS4_evalues_two_scales_m2.csv,
#          results/sessioninfo_evalues.txt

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

res <- map_dfr(c("2016-2019", "2020-2022"), function(per) {
  pd <- period_design(frame, per); d <- dat %>% filter(period == per) %>% droplevels()
  stopifnot(nrow(d) == c(`2016-2019` = 13413, `2020-2022` = 9855)[[per]])
  run_ipw_sets(m2_sets(d, per), PS_M2, MAIN_Y, pd$des, pd$key) %>% mutate(period = per)
}) %>% mutate(outcome = str_remove(outcome, "^y_"))
check_same(res, main %>% select(period, outcome, rd, rd_lo, rd_hi), "principal")
ev_use <- evalue_rr(res$rr, res$rr_lo, res$rr_hi)
ev_nu <- evalue_rr(res$rr_nonuse, res$rr_nonuse_lo, res$rr_nonuse_hi)
res <- res %>% mutate(evalue_use_point = ev_use[, 1], evalue_use_ci = ev_use[, 2],
                      evalue_nonuse_point = ev_nu[, 1], evalue_nonuse_ci = ev_nu[, 2]) %>%
  left_join(main %>% select(period, outcome, ev_pub = evalue_point, ev_ci_pub = evalue_ci, rr_pub = rr), by = c("period", "outcome"))
d_ev <- max(abs(c(res$evalue_use_point - res$ev_pub, res$evalue_use_ci - res$ev_ci_pub, res$rr - res$rr_pub)))
message("E-values de uso frente a los publicados: máx. |dif| = ", signif(d_ev, 3)); stopifnot(d_ev < 1e-8)
# coherencia: el RR de no uso debe ir en sentido protector cuando el RD es positivo
stopifnot(all(res$rr_nonuse[res$outcome != "anc_num"] < 1 | res$rd[res$outcome != "anc_num"] <= 0))
res <- res %>% select(-ev_pub, -ev_ci_pub, -rr_pub) %>% mutate(outcome = factor(outcome, OUT_ORDER)) %>% arrange(period, outcome) %>%
  mutate(outcome = as.character(outcome))
write_csv(res %>% select(period, outcome, mu0, mu1, rd, rd_lo, rd_hi, rr, rr_lo, rr_hi, evalue_use_point, evalue_use_ci,
                         rr_nonuse, rr_nonuse_lo, rr_nonuse_hi, evalue_nonuse_point, evalue_nonuse_ci, n, n_imp),
          file.path(RES_DIR, "evalues_m2.csv"))
f3 <- function(x) if_else(is.na(x), "", sprintf("%.3f", x)); f2 <- function(x) if_else(is.na(x), "", sprintf("%.2f", x))
tab <- res %>% transmute(Period = period, Outcome = OUT_LAB[outcome],
                         `Use: RR (95% CI)` = sprintf("%s (%s to %s)", f3(rr), f3(rr_lo), f3(rr_hi)),
                         `Use: E-value, point` = f2(evalue_use_point), `Use: E-value, CI limit` = f2(evalue_use_ci),
                         `Non-use: RR (95% CI)` = if_else(is.na(rr_nonuse), "", sprintf("%s (%s to %s)", f3(rr_nonuse), f3(rr_nonuse_lo), f3(rr_nonuse_hi))),
                         `Non-use: E-value, point` = f2(evalue_nonuse_point), `Non-use: E-value, CI limit` = f2(evalue_nonuse_ci))
write_csv(tab, file.path(OUT, "tableS4_evalues_two_scales_m2.csv"))
print(as.data.frame(tab), right = FALSE)
b <- res %>% filter(outcome != "anc_num")
message("Rangos (9 desenlaces binarios, ambos periodos): uso punto ", paste(sprintf("%.2f", range(b$evalue_use_point)), collapse = "-"),
        "; uso IC ", paste(sprintf("%.2f", range(b$evalue_use_ci)), collapse = "-"),
        "; no uso punto ", paste(sprintf("%.2f", range(b$evalue_nonuse_point)), collapse = "-"),
        "; no uso IC ", paste(sprintf("%.2f", range(b$evalue_nonuse_ci)), collapse = "-"))
writeLines(capture.output(sessionInfo()), file.path(RES_DIR, "sessioninfo_evalues.txt"))
message("Hecho")
