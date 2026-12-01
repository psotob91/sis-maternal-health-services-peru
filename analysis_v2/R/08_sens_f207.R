# analysis_v2 — paso 8: sensibilidades F2-07 sobre M1 (IM m = 5 + Rubin; varianza por M-estimation
# con el diseño completo, como 06_mest.R):
#   (i)   AIPW doblemente robusto para el ATT (modelo de desenlace logístico / Poisson con las
#         columnas del PS, ponderado por wgn_fin, ajustado en los controles); varianza por la IF del
#         AIPW apilando PS y modelo de desenlace (ver mest_functions.R). Validación: con PS y modelo
#         de desenlace fijos la IF reproduce la linealización de svyby + svycontrast.
#   (ii)  restricción a hijos <= 24 meses (IPW M-est; nueva imputación m = 5 en 2020-2022).
#   (iii) E-values (VanderWeele & Ding 2017) del RR de M1 (M-est) y del límite del IC más cercano a 1.
# Salida: results_v2/sens_f207.csv, results_v2/validation_aipw.csv

source(here::here("analysis_v2", "R", "00_setup.R"))
source(here("analysis_v2", "R", "mest_functions.R"))
source(here("analysis_v2", "R", "m1_data.R"))
suppressPackageStartupMessages({ library(survey); library(rms); library(mice) })
M_USE <- 5
set.seed(SEED)

lb <- load_lb()
frame <- build_frame()

get_sets <- function(d, per, max_age) {
  if (!any(d$reduced)) return(list(d))
  if (max_age == 12) {
    imp <- readRDS(file.path(DATA_DIR, paste0("mice_m1_", per, ".rds")))
  } else {
    f <- file.path(DATA_DIR, paste0("mice_m1_age", max_age, "_", per, ".rds"))
    if (file.exists(f)) imp <- readRDS(f) else { imp <- impute_m1(d, M_USE, SEED); saveRDS(imp, f) }
  }
  stopifnot(nrow(complete(imp, 1)) == nrow(d))
  map(seq_len(M_USE), function(i) {
    ci <- complete(imp, i)
    stopifnot(all(ci$tto == d$tto), all(ci$etnia[!is.na(d$etnia)] == d$etnia[!is.na(d$etnia)]))
    dd <- d; dd$etnia <- ci$etnia; dd$ocup <- ci$ocup; dd })
}

one_set <- function(dd, des_full, idx, estimator, validate = FALSE) {
  X <- model.matrix(PS_F, data = dd); q <- qr(X); X <- X[, sort(q$pivot[seq_len(q$rank)]), drop = FALSE]
  beta <- fit_ps(X, dd$tto, dd$wgn_fin)
  e <- as.vector(expit(X %*% beta)); w_att <- dd$wgn_fin * if_else(dd$tto == 1, 1, e / (1 - e))
  des_an <- svydesign(ids = ~suppsu, strata = ~supstrata, weights = ~w_att, data = dd %>% mutate(w_att = w_att))
  map_dfr(MAIN_Y, function(k) {
    cnt <- k == "y_anc_num"
    f <- if (estimator == "AIPW") aipw_if(X, dd$tto, dd$wgn_fin, beta, dd[[k]], count = cnt) else
      ipw_if(X, dd$tto, dd$wgn_fin, beta, dd[[k]])
    V <- design_vcov(f$IF, des_full, idx); s <- contrasts_from(f$mu1, f$mu0, V)
    out <- tibble(outcome = k, mu1 = f$mu1, mu0 = f$mu0, rd = f$mu1 - f$mu0, lrr = log(f$mu1 / f$mu0),
                  se_rd = s[["se_rd"]], se_lrr = s[["se_lrr"]],
                  converged = if (estimator == "AIPW") f$converged else NA)
    if (validate && estimator == "AIPW") {
      Vn <- design_vcov(f$IF_naive, des_an, seq_len(nrow(dd)))
      se_if <- contrasts_from(f$mu1, f$mu0, Vn)[["se_rd"]]
      tmp <- dd %>% mutate(w_att = w_att, yv = .data[[k]], z = f$z)
      dsv <- svydesign(ids = ~suppsu, strata = ~supstrata, weights = ~w_att, data = tmp)
      by <- svyby(~ yv + z, ~ tto, dsv, svymean, na.rm = TRUE, covmat = TRUE)
      cf <- coef(by); nm <- names(cf)
      L <- setNames(rep(0, length(cf)), nm)
      L[nm == "1:yv"] <- 1; L[nm == "1:z"] <- -1; L[nm == "0:z"] <- -1
      stopifnot(sum(abs(L)) == 3)
      ctr <- svycontrast(by, L)
      out <- out %>% mutate(rd_svy = as.numeric(coef(ctr)), se_svy = as.numeric(SE(ctr)), se_if_naive = se_if)
    }
    out
  }) %>% mutate(n = nrow(dd))
}

pool <- function(r, df_com) r %>% group_by(outcome) %>% group_modify(function(x, ...) {
  m <- rubin(x$rd, x$se_rd, df_com); l <- rubin(x$lrr, x$se_lrr, df_com)
  tibble(n = mean(x$n), mu0 = mean(x$mu0), mu1 = mean(x$mu1), rd = m[["est"]], se_rd = m[["se"]],
         rd_lo = m[["est"]] - qt(.975, m[["df"]]) * m[["se"]], rd_hi = m[["est"]] + qt(.975, m[["df"]]) * m[["se"]],
         p = 2 * pt(-abs(m[["est"]] / m[["se"]]), m[["df"]]), fmi = m[["fmi"]],
         rr = exp(l[["est"]]), rr_lo = exp(l[["est"]] - qt(.975, l[["df"]]) * l[["se"]]),
         rr_hi = exp(l[["est"]] + qt(.975, l[["df"]]) * l[["se"]]),
         all_converged = all(x$converged %in% c(TRUE, NA)))
}) %>% ungroup()

res <- list(); val <- list()
for (per in c("2016-2019", "2020-2022")) {
  fr <- frame %>% filter(period == per)
  des_full <- svydesign(ids = ~suppsu, strata = ~supstrata, weights = ~wt, data = fr)
  df_com <- degf(des_full); key <- paste(fr$year, fr$caseid)
  for (spec in list(list(name = "AIPW (DR), M-est, IM m=5", age = 12, est = "AIPW"),
                    list(name = "IPW M-est, hijos <= 24 meses, IM m=5", age = 24, est = "IPW"))) {
    message(per, " | ", spec$name)
    d <- build_m1(lb, spec$age) %>% filter(period == per) %>% droplevels()
    sets <- get_sets(d, per, spec$age)
    r <- imap_dfr(sets, function(dd, i) {
      idx <- match(paste(dd$year, dd$caseid), key); stopifnot(!anyNA(idx))
      one_set(dd, des_full, idx, spec$est, validate = spec$est == "AIPW" && i == 1) %>% mutate(imp = i)
    })
    if (spec$est == "AIPW") val[[per]] <- r %>% filter(imp == 1) %>% mutate(period = per)
    res[[paste(per, spec$name)]] <- pool(r, df_com) %>%
      mutate(analysis = spec$name, period = per, n_tratados = sum(d$tto == 1), n_controles = sum(d$tto == 0),
             n_reducido = sum(d$reduced))
  }
}

# (iii) E-values sobre M1 (M-est, IM m = 5) de 06_mest.R
m1 <- read_csv(file.path(RES_DIR, "m1_mest.csv"), show_col_types = FALSE) %>%
  filter(startsWith(analysis, "M1"), construct == "Mantenido")
ev <- evalue_rr(m1$rr, m1$rr_lo, m1$rr_hi)
evt <- m1 %>% transmute(analysis = "E-value (M1, M-est)", period, outcome = paste0("y_", outcome), n, mu0, mu1,
                        rd, rd_lo, rd_hi, rr, rr_lo, rr_hi,
                        evalue_point = ev[, "evalue_point"], evalue_ci = ev[, "evalue_ci"],
                        prevalence_control = if_else(outcome == "anc_num", NA_real_, mu0))
# verificación cruzada con el paquete EValue (si está instalado)
if (requireNamespace("EValue", quietly = TRUE)) {
  chk <- map_dbl(seq_len(nrow(m1)), function(i)
    EValue::evalues.RR(m1$rr[i], m1$rr_lo[i], m1$rr_hi[i])["E-values", "point"])
  stopifnot(max(abs(chk - ev[, "evalue_point"])) < 1e-8)
}

out <- bind_rows(bind_rows(res), evt) %>% mutate(outcome = str_remove(outcome, "^y_")) %>%
  select(analysis, period, outcome, everything())
write_csv(out, file.path(RES_DIR, "sens_f207.csv"))
v <- bind_rows(val) %>% mutate(d_rd = abs(rd - rd_svy), rel_se = abs(se_if_naive - se_svy) / se_svy)
write_csv(v %>% select(period, outcome, rd, rd_svy, se_if_naive, se_svy, d_rd, rel_se, se_rd, converged),
          file.path(RES_DIR, "validation_aipw.csv"))
message("Validación AIPW (PS y modelo fijos vs svyby/svycontrast): máx |dif RD| = ", signif(max(v$d_rd), 3),
        "; máx dif rel EE = ", signif(max(v$rel_se), 3))
writeLines(capture.output(sessionInfo()), file.path(RES_DIR, "sessioninfo_f207.txt"))
message("Hecho F2-07")
