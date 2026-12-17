# Paso 5: otros estimadores con el modelo sin región natural (M1) y reglas de robustez.
# Por periodo, sobre las 5 imputaciones de M1 + Rubin:
#   E1 IPW (principal, referencia)            — IF apilada (PS + Hájek), diseño completo
#   E2 AIPW, modelo de desenlace completo (ML) — IF apilada (PS + desenlace + medias)
#   E3 AIPW, modelo parsimonioso (ML)          — idem
#   E4 AIPW, completo + Firth (brglm2 AS_mean) — IF con pan ML (equivalente de primer orden)
#   E5 AIPW, parsimonioso + Firth              — idem
#   E6 Entropy balancing (WeightIt "ebal", ATT, s.weights = wgn_fin; momentos 1 de las covariables
#      del PS de M1 y cuadrados de edad y rango de riqueza) + Hájek vía glm_weightit (M-estimation de
#      WeightIt que incluye la estimación de los pesos; cluster = PSU; NO incluye estratos).
# Modelo parsimonioso: macrorregión natural ENDES (SHREGION de RECH23: Lima Metropolitana / Resto
# Costa / Sierra / Selva) + edad lineal + rango de riqueza lineal + educación + paridad + área + año +
# lengua (3) + trabajo + estado civil + tipo de nacimiento + sexo.
# Diagnóstico: EPV en los controles y SMD del puntaje pronóstico (modelo completo ML, completo Firth y
# parsimonioso) con los pesos IPW y con los pesos ebal.
# Salidas: results/m1_estimators.csv, results/m1_prognostic_smd.csv

source(here::here("analysis", "R", "00_setup.R"))
source(here("analysis", "R", "mest_functions.R"))
source(here("analysis", "R", "m1_data.R"))
suppressPackageStartupMessages({ library(survey); library(rms); library(mice); library(WeightIt) })
# WeightIt usa rootSolve para el entropy balancing solo si está instalado (si no, otro algoritmo, con diferencias mínimas)
stopifnot(requireNamespace("rootSolve", quietly = TRUE))
M_USE <- 5
set.seed(SEED)

# ---- región natural ENDES (SHREGION, RECH23), unida por hogar (hhid = caseid sin la línea) ----
dat <- add_macro(build_m1(load_lb(), 12), read_shregion())
stopifnot(!anyNA(dat$macro))
write_csv(dat %>% count(period, region, macro) %>% pivot_wider(names_from = macro, values_from = n, values_fill = 0),
          file.path(RES_DIR, "region_macro_crosstab.csv"))

PARS_F <- ~ macro + edad + wealth_rank + educ + parity3 + area + yearf + etnia + ocup + marital + ch_tipo_nac + ch_sex
EBAL_F <- tto ~ edad + I(edad^2) + wealth_rank + I(wealth_rank^2) + region + area + educ + ocup + etnia + marital +
  yearf + ch_tipo_nac + parity3 + ch_sex
frame <- build_frame()

smd1 <- function(m0, Tt, w, R) {
  tr <- Tt == 1 & R; ct <- Tt == 0 & R
  mt <- weighted.mean(m0[tr], w[tr]); mc <- weighted.mean(m0[ct], w[ct])
  (mt - mc) / sqrt(weighted.mean((m0[tr] - mt)^2, w[tr]))
}

run_set <- function(dd, des_full, idx) {
  X <- model.matrix(PS_F, data = dd); q <- qr(X); X <- X[, sort(q$pivot[seq_len(q$rank)]), drop = FALSE]
  Z <- model.matrix(PARS_F, data = dd)
  beta <- fit_ps(X, dd$tto, dd$wgn_fin)
  e <- as.vector(expit(X %*% beta)); w_ipw <- dd$wgn_fin * if_else(dd$tto == 1, 1, e / (1 - e))
  W <- weightit(EBAL_F, data = dd, method = "ebal", estimand = "ATT", s.weights = "wgn_fin")
  w_ebal <- W$weights * dd$wgn_fin
  res <- list(); diag <- list()
  for (k in MAIN_Y) {
    y <- dd[[k]]; cnt <- k == "y_anc_num"; R <- !is.na(y)
    fits <- list(
      "IPW (principal)" = ipw_if(X, dd$tto, dd$wgn_fin, beta, y),
      "AIPW completo" = aipw_if(X, dd$tto, dd$wgn_fin, beta, y, count = cnt),
      "AIPW parsimonioso" = aipw_if(X, dd$tto, dd$wgn_fin, beta, y, count = cnt, Z = Z),
      "AIPW completo + Firth" = aipw_if(X, dd$tto, dd$wgn_fin, beta, y, count = cnt, firth = TRUE),
      "AIPW parsimonioso + Firth" = aipw_if(X, dd$tto, dd$wgn_fin, beta, y, count = cnt, Z = Z, firth = TRUE))
    for (nm in names(fits)) {
      f <- fits[[nm]]; s <- contrasts_from(f$mu1, f$mu0, design_vcov(f$IF, des_full, idx))
      res[[length(res) + 1]] <- tibble(estimator = nm, outcome = k, mu1 = f$mu1, mu0 = f$mu0, rd = f$mu1 - f$mu0,
                                       lrr = log(f$mu1 / f$mu0), se_rd = s[["se_rd"]], se_lrr = s[["se_lrr"]],
                                       df_com = degf(des_full), converged = f$converged %||% NA,
                                       n_par = f$n_par %||% NA, min_events = f$min_events %||% NA)
    }
    # entropy balancing + glm_weightit (M-estimation de WeightIt, cluster = PSU, sin estratos)
    dk <- dd; dk$yy <- y
    if (any(!R)) {   # glm_weightit exige las mismas filas que el objeto weightit: se re-balancea en los observados
      dk <- dk[R, ]
      Wk <- weightit(EBAL_F, data = dk, method = "ebal", estimand = "ATT", s.weights = "wgn_fin")
    } else Wk <- W
    g <- glm_weightit(yy ~ tto, data = dk, family = if (cnt) quasipoisson else quasibinomial, weightit = Wk,
                      cluster = ~suppsu)
    b <- coef(g); V <- vcov(g); inv <- if (cnt) exp else plogis; dv <- if (cnt) exp else function(x) plogis(x) * (1 - plogis(x))
    e0 <- b[[1]]; e1 <- b[[1]] + b[[2]]; p0 <- inv(e0); p1 <- inv(e1)
    grd <- c(dv(e1) - dv(e0), dv(e1)); glr <- c(dv(e1) / p1 - dv(e0) / p0, dv(e1) / p1)
    res[[length(res) + 1]] <- tibble(estimator = "Entropy balancing", outcome = k, mu1 = p1, mu0 = p0, rd = p1 - p0,
                                     lrr = log(p1 / p0), se_rd = sqrt(drop(t(grd) %*% V %*% grd)),
                                     se_lrr = sqrt(drop(t(glr) %*% V %*% glr)),
                                     df_com = length(unique(dk$suppsu)) - 1, converged = NA, n_par = NA, min_events = NA)
    # SMD pronóstico (puntajes de los tres modelos de desenlace) con pesos IPW y ebal
    for (pm in c("AIPW completo", "AIPW completo + Firth", "AIPW parsimonioso")) {
      m0 <- fits[[pm]]$m0
      diag[[length(diag) + 1]] <- tibble(outcome = k, prognostic_model = pm,
                                         smd_ipw_weights = smd1(m0, dd$tto, w_ipw, R),
                                         smd_ebal_weights = smd1(m0, dd$tto, w_ebal, R),
                                         epv = fits[[pm]]$min_events / fits[[pm]]$n_par)
    }
  }
  wp <- function(w, g) map_dbl(levels(dd$macro), ~ sum(w[dd$tto == g & dd$macro == .x]) / sum(w[dd$tto == g]))
  macro <- tibble(macro = levels(dd$macro), T = wp(dd$wgn_fin, 1), C_raw = wp(dd$wgn_fin, 0), C_ipw = wp(w_ipw, 0),
                  C_ebal = wp(w_ebal, 0)) %>%
    mutate(across(c(C_raw, C_ipw, C_ebal), ~ (T - .x) / sqrt(T * (1 - T)), .names = "smd_{.col}")) %>%
    rename_with(~ str_remove(.x, "_C"), starts_with("smd_"))
  list(res = bind_rows(res), diag = bind_rows(diag), macro = macro)
}

all_res <- list(); all_diag <- list(); all_macro <- list()
for (per in c("2016-2019", "2020-2022")) {
  d <- dat %>% filter(period == per) %>% droplevels()
  fr <- frame %>% filter(period == per)
  des_full <- svydesign(ids = ~suppsu, strata = ~supstrata, weights = ~wt, data = fr)
  key <- paste(fr$year, fr$caseid)
  sets <- if (any(d$reduced)) {
    imp <- readRDS(file.path(DATA_DIR, paste0("mice_m1_", per, ".rds")))
    map(seq_len(M_USE), function(i) { ci <- complete(imp, i)
      stopifnot(all(ci$tto == d$tto)); dd <- d; dd$etnia <- ci$etnia; dd$ocup <- ci$ocup; dd })
  } else list(d)
  out <- imap(sets, function(dd, i) {
    message(per, " imputación ", i)
    idx <- match(paste(dd$year, dd$caseid), key); stopifnot(!anyNA(idx))
    r <- run_set(dd, des_full, idx); r$res$imp <- i; r$diag$imp <- i; r
  })
  rr <- bind_rows(map(out, "res"))
  all_macro[[per]] <- out[[1]]$macro %>% mutate(period = per, .before = 1)
  pooled <- rr %>% group_by(estimator, outcome) %>% group_modify(function(x, ...) {
    m <- rubin(x$rd, x$se_rd, x$df_com[1]); l <- rubin(x$lrr, x$se_lrr, x$df_com[1])
    tibble(mu0 = mean(x$mu0), mu1 = mean(x$mu1), rd = m[["est"]], se_rd = m[["se"]],
           rd_lo = m[["est"]] - qt(.975, m[["df"]]) * m[["se"]], rd_hi = m[["est"]] + qt(.975, m[["df"]]) * m[["se"]],
           fmi = m[["fmi"]], rr = exp(l[["est"]]), rr_lo = exp(l[["est"]] - qt(.975, l[["df"]]) * l[["se"]]),
           rr_hi = exp(l[["est"]] + qt(.975, l[["df"]]) * l[["se"]]),
           all_converged = all(x$converged %in% c(TRUE, NA)), n_par = mean(x$n_par), min_events = mean(x$min_events))
  }) %>% ungroup() %>% mutate(period = per)
  all_res[[per]] <- pooled
  all_diag[[per]] <- bind_rows(map(out, "diag")) %>% group_by(outcome, prognostic_model) %>%
    summarise(across(c(smd_ipw_weights, smd_ebal_weights, epv), mean), .groups = "drop") %>% mutate(period = per)
}
res <- bind_rows(all_res) %>% mutate(outcome = str_remove(outcome, "^y_"))
ref <- res %>% filter(estimator == "IPW (principal)") %>% select(period, outcome, rd_ipw = rd, se_ipw = se_rd)
res <- res %>% left_join(ref, by = c("period", "outcome")) %>%
  mutate(diff_vs_ipw_in_se = (rd - rd_ipw) / se_ipw, near_ipw = abs(rd - rd_ipw) < 0.5 * se_ipw,
         near_zero = abs(rd) < 0.5 * se_ipw, ci_includes_0 = rd_lo <= 0 & rd_hi >= 0) %>%
  select(period, outcome, estimator, everything())
write_csv(res, file.path(RES_DIR, "m1_estimators.csv"))
write_csv(bind_rows(all_diag) %>% mutate(outcome = str_remove(outcome, "^y_")), file.path(RES_DIR, "m1_prognostic_smd.csv"))

# ---- reglas de robustez con el modelo sin región natural (mismas reglas que en 07_main_analysis.R) -----------------
rules <- res %>% filter(!estimator %in% c("IPW (principal)", "AIPW completo")) %>% group_by(period, outcome) %>%
  summarise(all_near_ipw = all(near_ipw), any_zero_or_ci0 = any(near_zero | ci_includes_0),
            max_abs_dev_se = max(abs(diff_vs_ipw_in_se)), rd_min = min(rd), rd_max = max(rd), .groups = "drop") %>%
  mutate(rule = case_when(any_zero_or_ci0 ~ "R2", all_near_ipw ~ "R1", TRUE ~ "R3"))
stopifnot(nrow(rules) == 20)
write_csv(rules, file.path(RES_DIR, "m1_rules.csv"))

# ---- balance de la región natural con el modelo sin región natural (que no la incluye; primera imputación) --------
write_csv(bind_rows(all_macro), file.path(RES_DIR, "m1_macro_balance.csv"))
writeLines(capture.output(sessionInfo()), file.path(RES_DIR, "sessioninfo_m1_estimators.txt"))
message("Hecho")
