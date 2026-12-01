# analysis_v2 — paso 5: especificación decidida M1 (tracker fase2-analisis) con inferencia NAIVE
# (linealización del diseño con pesos fijos, como 2024; sin M-estimation todavía).
#
# M1 = C1 (lengua materna por código, 3 categorías; extranjeras excluidas por código)
#    + C2b (rango percentil ponderado de v191 dentro de año, rcs 5)
#    + C3 (paridad bord 1 / 2-3 / >=4)
#    + C4 (m15 por código; 27 y 42 institucionales en todos los años; 32 según la definición INEI,
#          ver FAC_DEF abajo)
#    + C5 (incluye madres cuyo último hijo murió)
#    + F2-12 (retiene el cuestionario reducido 2020-2021; imputación múltiple de lengua materna y
#             trabajo, m = 20, mice).
# Constructos de desenlace: los actuales (APN con cualquier proveedor; control del RECIÉN NACIDO
# m70-m72). Variante comparativa C7/C8 (APN con >= 1 visita calificada; control postnatal materno).
# Sensibilidades: (a) excluir cuestionario reducido (casos completos, como 2024); (b) indicador de
# faltante; (c) C4b (clasificación alternativa de m15 = 32).
#
# Supuestos (declarados):
#   - Las mujeres con v131 faltante (cuestionario reducido) no hablan lengua extranjera como lengua
#     materna (en el resto de la muestra la prevalencia es ~0.2 %); se imputan en 3 categorías.
#   - MAR: dado tratamiento, covariables del PS, desenlaces, año, región y peso muestral, la falta de
#     v131 / v731 no depende de sus valores (es por modo de entrevista). [S]
#   - Desenlaces faltantes se imputan solo como predictores ("impute, then delete"): el análisis usa
#     los desenlaces observados (casos completos por desenlace, como 2024).
#   - Rubin con gl de Barnard-Rubin; gl de datos completos = nº PSU - nº estratos del diseño.

source(here::here("analysis_v2", "R", "00_setup.R"))
suppressPackageStartupMessages({ library(survey); library(rms); library(mice) })

M_IMP   <- as.integer(Sys.getenv("M_IMP", unset = "20"))   # 20 en la corrida final
FAC_DEF <- Sys.getenv("FAC_DEF", unset = "inei")   # "inei" -> ver INEI_32 ; "alt" -> la otra
INEI_32 <- as.logical(Sys.getenv("INEI_32_INSTITUTIONAL", unset = "FALSE"))  # fijado tras leer el informe

lb <- readRDS(file.path(DATA_DIR, "last_births.rds")) %>%
  mutate(period = if_else(year <= 2019, "2016-2019", "2020-2022"),
         working = case_when(v731 == 0 ~ "No trabaja", v731 %in% 1:3 ~ "Trabaja"))

OUT_LAB <- c(anc1 = "APN >=1", anc4 = "APN >=4", anc6 = "APN >=6", anc_num = "N visitas APN",
             parto = "Parto personal calificado", fac = "Parto institucional",
             facsk = "Parto institucional + calificado", pn2 = "Control postnatal <=2 d",
             pn7 = "Control postnatal <=7 d", pn30 = "Control postnatal <=30 d")

# ---- muestra M1 (flujo) ------------------------------------------------------------------
period_of <- function(y) if_else(y <= 2019, "2016-2019", "2020-2022")
steps_m1 <- list(
  "1 Nacimientos 5 años previos (REC41)" = function(d) d,
  "2 Último nacimiento (midx == 1)" = function(d) filter(d, midx == 1),
  "3 Entrevista completa (v015 == 1)" = function(d) filter(d, v015 == 1),
  "4 Edad 15-49 (v012 >= 15)" = function(d) filter(d, v012 >= 15),
  "5 Lengua materna no extranjera (por código; faltantes retenidos e imputados)" = function(d) filter(d, is.na(etnia_c) | etnia_c != "Extranjera"),
  "6 Niño <= 12 meses (v008 - b3; vivos y fallecidos)" = function(d) filter(d, !is.na(age_m_all), age_m_all <= 12),
  "7 Solo SIS o ningún seguro" = function(d) filter(d, !is.na(tto_c)),
  "8 Covariables del PS completas (salvo lengua y trabajo, imputadas)" = function(d) filter(d, !is.na(v106), !is.na(v502), !is.na(tipo_c), !is.na(parity3), !is.na(sex_c), !is.na(wealth_rank))
)
# REC41 totals (step 1) are not in last_births (only midx == 1): take them from flow_v2 (S_all)
flow_prev <- read_csv(file.path(RES_DIR, "flow_v2.csv"), show_col_types = FALSE, col_types = cols(year = "c")) %>%
  filter(version != "M1")
run_flow_m1 <- function(d) {
  cur <- d; out <- list()
  for (k in 2:length(steps_m1)) {
    cur <- steps_m1[[k]](cur)
    out[[k]] <- cur %>% count(year, name = "n") %>% mutate(step_no = k, step = names(steps_m1)[k])
  }
  s1 <- flow_prev %>% filter(version == "S_all", step_no == 1, year != "Total") %>%
    transmute(year = as.integer(year), n, step_no = 1L, step = names(steps_m1)[1])
  o <- bind_rows(s1, bind_rows(out)) %>% mutate(period = period_of(year), year = as.character(year))
  o <- bind_rows(o, o %>% group_by(period, step_no, step) %>% summarise(n = sum(n)) %>% mutate(year = "Total"))
  o %>% arrange(period, year, step_no) %>% group_by(period, year) %>%
    mutate(n_excluded = lag(n) - n, version = "M1") %>% ungroup() %>%
    select(version, period, year, step_no, step, n, n_excluded)
}
flow_m1 <- run_flow_m1(lb)
write_csv(bind_rows(flow_prev, flow_m1), file.path(RES_DIR, "flow_v2.csv"))

samp <- reduce(steps_m1[2:8], function(d, f) f(d), .init = lb)

# ---- variables del análisis ----------------------------------------------------------------
fac_main <- if (INEI_32) "fac_c4b" else "fac_c4"
fac_alt  <- if (INEI_32) "fac_c4" else "fac_c4b"
mk_vars <- function(d) d %>% transmute(
  year, caseid, period, suppsu, supstrata, wgn_fin, tto = tto_c,
  edad = v012, region = factor(region), area = factor(area_v1), educ = factor(educ_v1),
  ocup = factor(working), etnia = factor(etnia_c, levels = c("Castellano", "Quechua", "Aymara/otras nativas")),
  wealth_rank, marital = factor(marital_v1), yearf = factor(year), ch_tipo_nac = factor(tipo_c),
  parity3, ch_sex = factor(sex_c), reduced = is.na(etnia_c) | is.na(working),
  y_anc1 = anc1_v1, y_anc4 = anc4_v1, y_anc6 = anc6_v1, y_anc_num = anc_num_v1, y_parto = parto_c,
  y_fac = .data[[fac_main]], y_facsk = .data[[sub("fac_", "facsk_", fac_main)]],
  y_pn2 = pn2_c, y_pn7 = pn7_c, y_pn30 = pn30_c,
  # variantes
  y_anc1_c7 = anc1_c7, y_anc4_c7 = anc4_c7, y_anc6_c7 = anc6_c7,
  y_pn2_c8 = pn2_c8, y_pn7_c8 = pn7_c8, y_pn30_c8 = pn30_c8,
  y_fac_alt = .data[[fac_alt]], y_facsk_alt = .data[[sub("fac_", "facsk_", fac_alt)]])
dat <- mk_vars(samp)

PS_F <- tto ~ rcs(edad, 5) + region + area + educ + ocup + etnia + rcs(wealth_rank, 5) +
  marital + yearf + ch_tipo_nac + parity3 + ch_sex

# ---- estimación en un conjunto de datos completo -------------------------------------------
est_one <- function(des, yv, count) {
  fit <- svyglm(as.formula(paste(yv, "~ tto")), design = des,
                family = if (count) quasipoisson() else quasibinomial())
  b <- coef(fit); V <- vcov(fit)
  inv <- if (count) exp else plogis
  dinv <- if (count) exp else function(e) plogis(e) * (1 - plogis(e))
  e0 <- b[[1]]; e1 <- b[[1]] + b[[2]]; p0 <- inv(e0); p1 <- inv(e1)
  g_rd <- c(dinv(e1) - dinv(e0), dinv(e1)); g_lrr <- c(dinv(e1) / p1 - dinv(e0) / p0, dinv(e1) / p1)
  g0 <- c(dinv(e0), 0); g1 <- c(dinv(e1), dinv(e1))
  q <- function(g) drop(t(g) %*% V %*% g)
  tibble(n_y = nrow(model.frame(fit)), po0 = p0, v_po0 = q(g0), po1 = p1, v_po1 = q(g1),
         rd = p1 - p0, v_rd = q(g_rd), lrr = log(p1 / p0), v_lrr = q(g_lrr))
}
analyse <- function(d, outcomes) {
  ps <- suppressWarnings(glm(PS_F, data = d, weights = wgn_fin, family = quasibinomial()))
  e <- fitted(ps)
  d$w <- d$wgn_fin * if_else(d$tto == 1, 1, e / (1 - e))
  des <- svydesign(ids = ~suppsu, strata = ~supstrata, weights = ~w, data = d)
  wc <- d$w[d$tto == 0]
  diag <- tibble(n = nrow(d), n_tratados = sum(d$tto == 1), n_controles = sum(d$tto == 0),
                 ess_controles = sum(wc)^2 / sum(wc^2), w_att_max = max(e[d$tto == 0] / (1 - e[d$tto == 0])),
                 df_com = degf(des))
  res <- map_dfr(outcomes, function(k) est_one(des, k, count = k == "y_anc_num") %>% mutate(outcome = k, .before = 1))
  bind_cols(res, diag)
}

# Rubin's rules (Barnard-Rubin df)
pool_rubin <- function(r) {
  m <- n_distinct(r$imp)
  r %>% group_by(outcome) %>% group_modify(function(x, ...) {
    one <- function(q, u) {
      qb <- mean(q); ub <- mean(u); b <- if (m > 1) var(q) else 0
      t <- ub + (1 + 1 / m) * b
      lambda <- if (t > 0) (1 + 1 / m) * b / t else 0
      dfc <- x$df_com[1]
      nu_old <- if (b > 0) (m - 1) / lambda^2 else Inf
      nu_obs <- (dfc + 1) / (dfc + 3) * dfc * (1 - lambda)
      nu <- if (is.finite(nu_old)) 1 / (1 / nu_old + 1 / nu_obs) else nu_obs
      r_ <- if (ub > 0) (1 + 1 / m) * b / ub else 0
      fmi <- (r_ + 2 / (nu + 3)) / (r_ + 1)
      if (b == 0) fmi <- 0
      c(est = qb, se = sqrt(t), df = nu, fmi = fmi)
    }
    a <- one(x$po0, x$v_po0); b1 <- one(x$po1, x$v_po1); c_ <- one(x$rd, x$v_rd); d_ <- one(x$lrr, x$v_lrr)
    tc <- function(z) qt(0.975, z[["df"]])
    tibble(n_y = mean(x$n_y),
           po0 = a[["est"]], po0_lo = a[["est"]] - tc(a) * a[["se"]], po0_hi = a[["est"]] + tc(a) * a[["se"]],
           po1 = b1[["est"]], po1_lo = b1[["est"]] - tc(b1) * b1[["se"]], po1_hi = b1[["est"]] + tc(b1) * b1[["se"]],
           rd = c_[["est"]], rd_se = c_[["se"]], rd_lo = c_[["est"]] - tc(c_) * c_[["se"]], rd_hi = c_[["est"]] + tc(c_) * c_[["se"]],
           rd_df = c_[["df"]], rd_fmi = c_[["fmi"]],
           rr = exp(d_[["est"]]), rr_lo = exp(d_[["est"]] - tc(d_) * d_[["se"]]), rr_hi = exp(d_[["est"]] + tc(d_) * d_[["se"]]),
           rr_fmi = d_[["fmi"]],
           n = mean(x$n), n_tratados = mean(x$n_tratados), n_controles = mean(x$n_controles),
           ess_controles = mean(x$ess_controles), w_att_max = mean(x$w_att_max))
  }) %>% ungroup()
}

fct_na_value_to_level_safe <- function(f) {
  if (!anyNA(f)) return(f)
  f <- addNA(f); levels(f)[is.na(levels(f))] <- "Faltante"; f
}

ALL_Y <- c(paste0("y_", names(OUT_LAB)), "y_anc1_c7", "y_anc4_c7", "y_anc6_c7", "y_pn2_c8", "y_pn7_c8",
           "y_pn30_c8", "y_fac_alt", "y_facsk_alt")

# ---- imputación múltiple (por periodo; solo si hay faltantes) -------------------------------
impute_period <- function(d) {
  if (!any(is.na(d$etnia) | is.na(d$ocup))) return(list(d))
  v <- d %>% mutate(lw = log(wgn_fin)) %>%
    select(tto, edad, region, area, educ, ocup, etnia, wealth_rank, marital, yearf, ch_tipo_nac,
           parity3, ch_sex, lw, y_anc_num, y_anc6, y_parto, y_fac, y_pn7, y_pn7_c8, y_anc4_c7)
  meth <- make.method(v)
  meth[c("etnia")] <- "polyreg"; meth[c("ocup")] <- "logreg"
  for (k in c("y_anc6", "y_parto", "y_fac", "y_pn7", "y_pn7_c8", "y_anc4_c7")) {
    v[[k]] <- factor(v[[k]]); if (any(is.na(v[[k]]))) meth[k] <- "logreg" else meth[k] <- ""
  }
  meth["y_anc_num"] <- if (any(is.na(v$y_anc_num))) "pmm" else ""
  set.seed(SEED)
  imp <- mice(v, m = M_IMP, method = meth, maxit = 15, printFlag = FALSE, seed = SEED)
  saveRDS(imp, file.path(DATA_DIR, paste0("mice_m1_", d$period[1], ".rds")))
  list(imp = imp, data = map(seq_len(M_IMP), function(i) {
    ci <- complete(imp, i); dd <- d; dd$etnia <- ci$etnia; dd$ocup <- ci$ocup; dd }))
}

set.seed(SEED)
results <- list(); diag_imp <- list()
for (per in c("2016-2019", "2020-2022")) {
  d <- dat %>% filter(period == per) %>% droplevels()   # años de otro periodo fuera del factor
  message(per, ": n = ", nrow(d), ", reducidos = ", sum(d$reduced))
  # M1 (MI)
  im <- impute_period(d)
  sets <- if (!is.null(im$data)) im$data else im
  r <- map_dfr(seq_along(sets), function(i) analyse(sets[[i]], ALL_Y) %>% mutate(imp = i))
  results[[paste("M1", per)]] <- pool_rubin(r) %>% mutate(analysis = "M1 (IM)", period = per)
  if (!is.null(im$imp)) {
    obs <- d %>% filter(!reduced)
    diag_imp[[per]] <- bind_rows(
      tibble(var = "etnia", level = levels(d$etnia),
             observed = as.numeric(prop.table(table(obs$etnia))),
             imputed = map_dbl(levels(d$etnia), function(l) mean(sapply(im$data, function(z) mean(z$etnia[d$reduced] == l))))),
      tibble(var = "ocup", level = levels(d$ocup),
             observed = as.numeric(prop.table(table(obs$ocup))),
             imputed = map_dbl(levels(d$ocup), function(l) mean(sapply(im$data, function(z) mean(z$ocup[d$reduced] == l)))))) %>%
      mutate(period = per, n_reduced = sum(d$reduced))
  }
  # (a) casos completos (excluye cuestionario reducido, como 2024)
  cc <- d %>% filter(!reduced)
  results[[paste("CC", per)]] <- pool_rubin(analyse(cc, ALL_Y) %>% mutate(imp = 1)) %>%
    mutate(analysis = "Sens. a: excluye cuestionario reducido", period = per)
  # (b) indicador de faltante
  mi <- d %>% mutate(etnia = fct_na_value_to_level_safe(etnia), ocup = fct_na_value_to_level_safe(ocup))
  results[[paste("MIND", per)]] <- pool_rubin(analyse(mi, ALL_Y) %>% mutate(imp = 1)) %>%
    mutate(analysis = "Sens. b: indicador de faltante", period = per)
}

res <- bind_rows(results)

# ---- etiquetas: desenlace base y constructo ---------------------------------------------------
res <- res %>% mutate(
  construct = case_when(str_detect(outcome, "_c7$|_c8$") ~ "C7/C8 (APN calificada; postnatal materno)",
                        str_detect(outcome, "_alt$") ~ "m15 = 32 clasificación alternativa (C4b)",
                        TRUE ~ "Mantenido (APN cualquier proveedor; control del recién nacido)"),
  outcome = str_remove(outcome, "^y_") %>% str_remove("_c7$|_c8$|_alt$"),
  outcome_label = OUT_LAB[outcome]) %>%
  select(analysis, period, construct, outcome, outcome_label, everything())
write_csv(res, file.path(RES_DIR, "m1_naive.csv"))
if (length(diag_imp)) write_csv(bind_rows(diag_imp), file.path(RES_DIR, "m1_imputation_check.csv"))
writeLines(c(paste("FAC_DEF / m15 = 32 institucional en M1:", INEI_32), paste("M =", M_IMP), paste("seed =", SEED),
             capture.output(sessionInfo())), file.path(RES_DIR, "m1_session.txt"))

# ---- tablas de conclusiones (markdown) -----------------------------------------------------
OUT_ORDER <- names(OUT_LAB)
s0 <- read_csv(file.path(RES_DIR, "scenarios.csv"), show_col_types = FALSE) %>% filter(scenario == "S0")
m1 <- res %>% filter(analysis == "M1 (IM)", str_detect(construct, "^Mantenido"))
f1 <- function(o, x) if_else(o == "anc_num", sprintf("%.2f", x), sprintf("%.2f", 100 * x))
ci <- function(o, e, l, h) paste0(f1(o, e), " (", f1(o, l), "; ", f1(o, h), ")")
cir <- function(e, l, h) sprintf("%.2f (%.2f; %.2f)", e, l, h)
conc <- s0 %>% select(period, outcome, rd0 = rd, rd0_lo = rd_lo, rd0_hi = rd_hi, rr0 = rr, rr0_lo = rr_lo, rr0_hi = rr_hi) %>%
  left_join(m1 %>% select(period, outcome, rd, rd_lo, rd_hi, rr, rr_lo, rr_hi, rd_fmi), by = c("period", "outcome")) %>%
  mutate(outcome = factor(outcome, OUT_ORDER)) %>% arrange(period, outcome) %>% mutate(outcome = as.character(outcome)) %>%
  mutate(sig0 = rd0_lo > 0 | rd0_hi < 0, sig1 = rd_lo > 0 | rd_hi < 0,
         delta = if_else(outcome == "anc_num", rd - rd0, 100 * (rd - rd0)),
         signo = if_else(sign(rd) == sign(rd0), "igual", "CAMBIA"),
         ic = case_when(sig0 == sig1 ~ if_else(sig1, "excluye 0 en ambos", "incluye 0 en ambos"),
                        sig1 ~ "CAMBIA: ahora excluye 0", TRUE ~ "CAMBIA: ahora incluye 0"),
         magnitud = if_else(outcome == "anc_num", sprintf("%+.2f visitas", delta),
                            sprintf("%+.2f pp%s", delta, if_else(abs(delta) > 1, " (>1 pp)", ""))),
         cambia = case_when(signo == "CAMBIA" | sig0 != sig1 ~ "Sí (inferencial)",
                            outcome != "anc_num" & abs(delta) > 1 ~ "Solo magnitud (>1 pp)",
                            outcome == "anc_num" & abs(delta) > 0.1 ~ "Solo magnitud (>0.1 visitas)",
                            TRUE ~ "No"))
md_table <- function(df) {
  c(paste0("| ", paste(names(df), collapse = " | "), " |"), paste0("|", paste(rep("---", ncol(df)), collapse = "|"), "|"),
    apply(df, 1, function(r) paste0("| ", paste(r, collapse = " | "), " |")))
}
t_conc <- conc %>% transmute(Periodo = period, Desenlace = OUT_LAB[outcome],
  `RD 2024 (S0)` = ci(outcome, rd0, rd0_lo, rd0_hi), `RD M1` = ci(outcome, rd, rd_lo, rd_hi),
  `RR 2024 (S0)` = cir(rr0, rr0_lo, rr0_hi), `RR M1` = cir(rr, rr_lo, rr_hi),
  Signo = signo, `IC del RD` = ic, `Cambio de magnitud` = magnitud, `¿Cambia la conclusión?` = cambia,
  `FMI (RD)` = sprintf("%.3f", rd_fmi))
write_csv(conc, file.path(RES_DIR, "m1_conclusions_vs_2024.csv"))

cons <- res %>% filter(analysis == "M1 (IM)", outcome %in% c("anc1", "anc4", "anc6", "pn2", "pn7", "pn30")) %>%
  mutate(k = if_else(str_detect(construct, "^Mantenido"), "mant", "c78")) %>%
  filter(k == "mant" | str_detect(construct, "^C7")) %>%
  select(period, outcome, k, po0, po1, rd, rd_lo, rd_hi, rr, rr_lo, rr_hi) %>%
  pivot_wider(names_from = k, values_from = c(po0, po1, rd, rd_lo, rd_hi, rr, rr_lo, rr_hi)) %>%
  mutate(outcome = factor(outcome, OUT_ORDER)) %>% arrange(period, outcome) %>% mutate(outcome = as.character(outcome))
t_cons <- cons %>% transmute(Periodo = period, Desenlace = OUT_LAB[outcome],
  `PO0/PO1 mantenido (%)` = sprintf("%.1f / %.1f", 100 * po0_mant, 100 * po1_mant),
  `RD mantenido` = ci(outcome, rd_mant, rd_lo_mant, rd_hi_mant), `RR mantenido` = cir(rr_mant, rr_lo_mant, rr_hi_mant),
  `PO0/PO1 C7/C8 (%)` = sprintf("%.1f / %.1f", 100 * po0_c78, 100 * po1_c78),
  `RD C7/C8` = ci(outcome, rd_c78, rd_lo_c78, rd_hi_c78), `RR C7/C8` = cir(rr_c78, rr_lo_c78, rr_hi_c78),
  `Δ RD (pp)` = sprintf("%+.2f", 100 * (rd_c78 - rd_mant)))

sens <- res %>% filter(str_detect(construct, "^Mantenido") | (str_detect(construct, "^m15") & analysis == "M1 (IM)")) %>%
  mutate(col = if_else(str_detect(construct, "^m15"), "M1 con m15 = 32 alternativo (C4b)", analysis)) %>%
  filter(!(str_detect(construct, "^m15") & !outcome %in% c("fac", "facsk"))) %>%
  mutate(txt = ci(outcome, rd, rd_lo, rd_hi)) %>% select(period, outcome, col, txt) %>%
  pivot_wider(names_from = col, values_from = txt) %>%
  mutate(outcome = factor(outcome, OUT_ORDER)) %>% arrange(period, outcome) %>%
  mutate(outcome = OUT_LAB[as.character(outcome)]) %>% rename(Periodo = period, Desenlace = outcome)
sens[is.na(sens)] <- "—"

dg <- res %>% filter(outcome == "parto", str_detect(construct, "^Mantenido")) %>%
  transmute(Análisis = analysis, Periodo = period, n = round(n), `n SIS` = round(n_tratados), `n sin seguro` = round(n_controles),
            `ESS controles` = round(ess_controles), `máx e/(1-e)` = round(w_att_max, 1))
fl <- flow_m1 %>% filter(year == "Total") %>% select(period, step_no, step, n, n_excluded) %>%
  pivot_wider(names_from = period, values_from = c(n, n_excluded)) %>%
  transmute(Paso = step, `2016-2019` = paste0(format(`n_2016-2019`, big.mark = ",", trim = TRUE), if_else(is.na(`n_excluded_2016-2019`), "", paste0(" (−", format(`n_excluded_2016-2019`, big.mark = ",", trim = TRUE), ")"))),
            `2020-2022` = paste0(format(`n_2020-2022`, big.mark = ",", trim = TRUE), if_else(is.na(`n_excluded_2020-2022`), "", paste0(" (−", format(`n_excluded_2020-2022`, big.mark = ",", trim = TRUE), ")"))))

out <- c("## T1 Conclusiones 2024 (S0) vs M1", "", md_table(t_conc), "",
         "## T2 Constructos mantenidos vs C7/C8 bajo M1", "", md_table(t_cons), "",
         "## T3 Sensibilidades (RD, IC 95%)", "", md_table(sens), "",
         "## T4 Muestra y pesos", "", md_table(dg), "",
         "## T5 Flujo M1", "", md_table(fl), "")
if (length(diag_imp)) out <- c(out, "## T6 Imputación: distribución observada vs imputada (reducidos)", "",
                               md_table(bind_rows(diag_imp) %>% mutate(across(c(observed, imputed), ~ sprintf("%.3f", .x))))) 
writeLines(out, file.path(RES_DIR, "m1_report_tables.md"), useBytes = TRUE)
message("Hecho M1")
