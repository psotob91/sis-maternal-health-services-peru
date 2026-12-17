# Funciones auxiliares para los análisis de sensibilidad (scripts 12-16) sobre M2.
# Requiere 00_setup.R, mest_functions.R y m1_data.R. No cambia nada del análisis principal: reproduce
# exactamente el estimador IPW (Hájek) con M-estimation de 07_main_analysis.R (mismo PS final de M2, mismo
# diseño PSU/estratos con IF = 0 fuera del dominio, mismas imputaciones m = 5 y reglas de Rubin) y lo
# aplica a submuestras, a otros diseños de varianza o a otras escalas del contraste.

suppressPackageStartupMessages({ library(survey); library(rms); library(mice) })

# PS final de M2: el elegido en la etapa de diseño (m2_design_summary.csv), igual que 07_main_analysis.R.
ps_m2 <- function() {
  cand <- list(it0 = PS_F_M2, it1 = update(PS_F_M2, . ~ . + macro:area),
               it2 = update(PS_F_M2, . ~ . + macro:area + region:area))
  dsum <- read_csv(file.path(RES_DIR, "m2_design_summary.csv"), show_col_types = FALSE)
  it <- unique(dsum$iteration[dsum$final]); stopifnot(length(it) == 1)
  cand[[it]]
}

# Conjuntos imputados de M2: LEE las imputaciones guardadas por 06_propensity_score_specification.R (12 meses) y 07_main_analysis.R (24) (nunca re-imputa, para
# que las cifras sean las mismas). Si el periodo no tiene cuestionario reducido, devuelve los datos tal cual.
m2_sets <- function(d, per, age = 12) {
  if (!any(d$reduced)) return(list(d))
  f <- file.path(DATA_DIR, paste0("mice_m2", if (age == 12) "" else paste0("_age", age), "_", per, ".rds"))
  if (!file.exists(f)) stop("Falta ", f, ": correr antes 07_main_analysis.R")
  imp <- readRDS(f); stopifnot(nrow(complete(imp, 1)) == nrow(d))
  map(seq_len(imp$m), function(i) {
    ci <- complete(imp, i)
    stopifnot(all(ci$tto == d$tto), all(ci$etnia[!is.na(d$etnia)] == d$etnia[!is.na(d$etnia)]))
    dd <- d; dd$etnia <- ci$etnia; dd$ocup <- ci$ocup; dd
  })
}

# Una corrida IPW-ATT con M-estimation en un conjunto de datos. Devuelve, por desenlace, mu1, mu0, RD, log RR
# del uso y log RR del NO uso [(1 - mu1) / (1 - mu0)] con sus EE por el método delta sobre la misma matriz de
# varianza de diseño de (mu1, mu0). 'des' = diseño completo del periodo; 'idx' = filas del dominio en 'des'.
ipw_one <- function(dd, fml, outcomes, des, idx) {
  X <- model.matrix(fml, data = dd); q <- qr(X); X <- X[, sort(q$pivot[seq_len(q$rank)]), drop = FALSE]
  beta <- fit_ps(X, dd$tto, dd$wgn_fin)
  e <- as.vector(expit(X %*% beta)); att <- if_else(dd$tto == 1, 1, e / (1 - e))
  wc <- (dd$wgn_fin * att)[dd$tto == 0]
  fits <- map(outcomes, function(k) ipw_if(X, dd$tto, dd$wgn_fin, beta, dd[[k]]))
  # varianza de diseño de todas las IF en una sola llamada (mismos bloques 2 x 2 que llamada por desenlace)
  VV <- design_vcov(do.call(cbind, map(fits, "IF")), des, idx)
  map_dfr(seq_along(outcomes), function(j) {
    k <- outcomes[j]; f <- fits[[j]]; b <- (2 * j - 1):(2 * j)
    V <- VV[b, b, drop = FALSE]
    s <- contrasts_from(f$mu1, f$mu0, V)
    cnt <- k == "y_anc_num"
    g_nu <- c(-1 / (1 - f$mu1), 1 / (1 - f$mu0))
    tibble(outcome = k, mu1 = f$mu1, mu0 = f$mu0, rd = f$mu1 - f$mu0, se_rd = s[["se_rd"]],
           lrr = log(f$mu1 / f$mu0), se_lrr = s[["se_lrr"]],
           lrr_nu = if (cnt) NA_real_ else log((1 - f$mu1) / (1 - f$mu0)),
           se_lrr_nu = if (cnt) NA_real_ else sqrt(drop(t(g_nu) %*% V %*% g_nu)),
           df_com = degf(des), n = nrow(dd), n_tratados = sum(dd$tto == 1), n_controles = sum(dd$tto == 0),
           n_y = sum(!is.na(dd[[k]])), ess_controles = sum(wc)^2 / sum(wc^2), att_max = max(att[dd$tto == 0]))
  })
}

# Rubin (mismas fórmulas que pool() de 07_main_analysis.R) para RD, log RR y log RR del no uso.
pool_ipw <- function(r) r %>% group_by(outcome) %>% group_modify(function(x, ...) {
  m <- rubin(x$rd, x$se_rd, x$df_com[1]); l <- rubin(x$lrr, x$se_lrr, x$df_com[1])
  tq <- function(z) qt(.975, z[["df"]])
  nu <- if (all(is.na(x$lrr_nu))) c(est = NA, se = NA, df = NA) else rubin(x$lrr_nu, x$se_lrr_nu, x$df_com[1])
  tibble(n_imp = nrow(x), n = mean(x$n), n_tratados = mean(x$n_tratados), n_controles = mean(x$n_controles),
         n_y = mean(x$n_y), ess_controles = mean(x$ess_controles), att_max = max(x$att_max),
         mu0 = mean(x$mu0), mu1 = mean(x$mu1), rd = m[["est"]], se_rd = m[["se"]], df = m[["df"]], fmi = m[["fmi"]],
         rd_lo = m[["est"]] - tq(m) * m[["se"]], rd_hi = m[["est"]] + tq(m) * m[["se"]],
         p = 2 * pt(-abs(m[["est"]] / m[["se"]]), m[["df"]]),
         rr = exp(l[["est"]]), rr_lo = exp(l[["est"]] - tq(l) * l[["se"]]), rr_hi = exp(l[["est"]] + tq(l) * l[["se"]]),
         rr_nonuse = exp(nu[["est"]]),
         rr_nonuse_lo = if (is.na(nu[["est"]])) NA_real_ else exp(nu[["est"]] - tq(nu) * nu[["se"]]),
         rr_nonuse_hi = if (is.na(nu[["est"]])) NA_real_ else exp(nu[["est"]] + tq(nu) * nu[["se"]]))
}) %>% ungroup()

# Corre IPW-M2 sobre una lista de conjuntos (imputaciones) y agrupa con Rubin.
run_ipw_sets <- function(sets, fml, outcomes, des, key) {
  r <- imap_dfr(sets, function(dd, i) {
    idx <- match(paste(dd$year, dd$caseid), key); stopifnot(!anyNA(idx))
    ipw_one(dd, fml, outcomes, des, idx) %>% mutate(imp = i)
  })
  pool_ipw(r)
}

# Diseño completo del periodo (como 07_main_analysis.R) y su clave de unión.
period_design <- function(frame, per) {
  fr <- frame %>% filter(period == per)
  list(des = svydesign(ids = ~suppsu, strata = ~supstrata, weights = ~wt, data = fr),
       key = paste(fr$year, fr$caseid), fr = fr)
}

# Comprobación: una fila recalculada debe reproducir la cifra publicada (m2_mest.csv) a precisión numérica.
check_same <- function(new, ref, what, tol = 1e-8) {
  j <- inner_join(new, ref, by = c("period", "outcome"), suffix = c("", ".ref"))
  stopifnot(nrow(j) == nrow(ref))
  d <- max(abs(c(j$rd - j$rd.ref, j$rd_lo - j$rd_lo.ref, j$rd_hi - j$rd_hi.ref)))
  message(what, ": máx. |diferencia| con la cifra publicada = ", signif(d, 3))
  if (d > tol) stop(what, " NO reproduce la cifra publicada")
  invisible(d)
}

OUT_LAB <- c(anc1 = "ANC >=1 visit", anc4 = "ANC >=4 visits", anc6 = "ANC >=6 visits", anc_num = "ANC: number of visits",
             parto = "Skilled birth attendance", fac = "Delivery in a health facility", facsk = "Institutional delivery",
             pn2 = "Newborn check <=2 days", pn7 = "Newborn check <=7 days", pn30 = "Newborn check <=30 days")
OUT_ORDER <- names(OUT_LAB)
# Escala de presentación: puntos porcentuales salvo el número de visitas (visitas).
k_scale <- function(o) if_else(o %in% c("anc_num", "y_anc_num"), 1, 100)
fmt_ci <- function(o, e, l, h, dig = 1) {
  if_else(is.na(e), "", sprintf(paste0("%.", dig, "f (%.", dig, "f to %.", dig, "f)"), k_scale(o) * e, k_scale(o) * l, k_scale(o) * h))
}
