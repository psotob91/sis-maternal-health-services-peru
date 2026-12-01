# analysis_v2 — funciones de M-estimation para el ATT por IPW (Hájek) con PS estimado.
# Ideas tomadas (solo lectura) de C:/sis-mortalidad-infantil/analysis_v2/R/mest.R y validate_mest.R.
#
# Ecuaciones apiladas, theta = (beta, mu1, mu0); w_i = peso muestral (wgn_fin), T_i tratamiento,
# X_i = fila de la matriz de diseño EXACTA del PS, e_i = expit(X_i beta), o_i = e_i / (1 - e_i),
# R_i = 1 si el desenlace no falta:
#   psi_beta = w X (T - e)
#   psi_mu1  = w T R (Y - mu1)
#   psi_mu0  = w (1 - T) o R (Y - mu0)
# Derivadas (do/dbeta = o X porque o = exp(X beta)):
#   d sum psi_beta / d beta' = -A,   A  = sum w e (1 - e) X X'        (definida positiva)
#   d sum psi_mu0  / d beta' = +H',  H  = sum w (1 - T) o R (Y - mu0) X
#   d sum psi_mu0  / d mu0   = -S0,  S0 = sum w (1 - T) o R ;  d sum psi_mu1 / d mu1 = -S1
# Linealización: beta^ - beta = A^-1 sum psi_beta ;  0 = sum psi_mu0 + H'(beta^ - beta) - S0 (mu0^ - mu0)
#   => IF_mu0,i = [ psi_mu0,i + H' A^-1 psi_beta,i ] / S0 ,   IF_mu1,i = psi_mu1,i / S1.
# Nota de signo: con A definida positiva como arriba el término de corrección SUMA. La expresión con
# "- H A^-1" de hallazgos_codigo.md §5.2 corresponde a definir A con el signo del jacobiano
# (A = d sum psi_beta / d beta' = -sum w e(1-e) X X'); es la misma cantidad. Se verifica
# numéricamente (jacobiano por diferencias finitas) en 06_mest.R.
# Varianza: Var(theta^) = Var_diseño( sum_i IF_i ), con los IF tratados como totales ya ponderados
# (los pesos están dentro de psi), por linealización de Taylor del diseño (svyrecvar).

expit <- function(x) 1 / (1 + exp(-x))

fit_ps <- function(X, Tt, w) {
  f <- suppressWarnings(glm.fit(X, Tt, weights = w, family = binomial(),
                                control = glm.control(epsilon = 1e-10, maxit = 200)))
  if (!f$converged) stop("PS no convergió")
  b <- f$coefficients
  if (anyNA(b)) stop("PS con coeficientes aliasados: revisar la matriz de diseño")
  b
}

# IF de (mu1, mu0) para un desenlace. Devuelve estimaciones, IF corregido y IF naive (H = 0).
ipw_if <- function(X, Tt, w, beta, y) {
  e <- as.vector(expit(X %*% beta)); o <- e / (1 - e)
  R <- as.numeric(!is.na(y)); yy <- ifelse(is.na(y), 0, y)
  S1 <- sum(w * Tt * R); S0 <- sum(w * (1 - Tt) * o * R)
  mu1 <- sum(w * Tt * R * yy) / S1; mu0 <- sum(w * (1 - Tt) * o * R * yy) / S0
  psi1 <- w * Tt * R * (yy - mu1)
  psi0 <- w * (1 - Tt) * o * R * (yy - mu0)
  psib <- X * (w * (Tt - e))
  A <- crossprod(X * (w * e * (1 - e)), X)
  H <- colSums(X * psi0)
  corr <- as.vector(psib %*% solve(A, H))
  list(mu1 = mu1, mu0 = mu0, S0 = S0, H = H,
       IF = cbind(mu1 = psi1 / S1, mu0 = (psi0 + corr) / S0),
       IF_naive = cbind(mu1 = psi1 / S1, mu0 = psi0 / S0))
}

# Varianza de diseño de la suma de IF (matriz n x k) en un diseño survey (survey.design2).
# 'idx' = posición de cada fila del IF dentro de las filas del diseño (resto = 0: fuera del dominio).
design_vcov <- function(IF, des, idx) {
  Z <- matrix(0, nrow(des$variables), ncol(IF)); Z[idx, ] <- IF
  survey::svyrecvar(Z, des$cluster, des$strata, des$fpc, postStrata = des$postStrata)
}

# Contrastes: RD y log RR con método delta.
contrasts_from <- function(mu1, mu0, V) {
  g_rd <- c(1, -1); g_lrr <- c(1 / mu1, -1 / mu0)
  c(se_mu1 = sqrt(V[1, 1]), se_mu0 = sqrt(V[2, 2]),
    se_rd = sqrt(drop(t(g_rd) %*% V %*% g_rd)), se_lrr = sqrt(drop(t(g_lrr) %*% V %*% g_lrr)))
}

# Reglas de Rubin (gl de Barnard-Rubin) para un escalar; con m = 1 devuelve la corrida única.
rubin <- function(est, se, df_com) {
  m <- length(est); qb <- mean(est); ub <- mean(se^2)
  b <- if (m > 1) var(est) else 0
  tv <- ub + (1 + 1 / m) * b
  lambda <- if (tv > 0) (1 + 1 / m) * b / tv else 0
  nu_obs <- (df_com + 1) / (df_com + 3) * df_com * (1 - lambda)
  nu <- if (b > 0) 1 / (1 / ((m - 1) / lambda^2) + 1 / nu_obs) else nu_obs
  r <- if (ub > 0) (1 + 1 / m) * b / ub else 0
  fmi <- if (b > 0) (r + 2 / (nu + 3)) / (r + 1) else 0
  c(est = qb, se = sqrt(tv), df = nu, fmi = fmi)
}

# ---- AIPW (doblemente robusto) para el ATT ----------------------------------------------------
# Estimador (normalizado, casos completos por desenlace R):
#   mu1 = sum w T R Y / S1
#   mu0 = a + b,  a = sum w T R m0(X) / S1 ,  b = sum w (1-T) o R (Y - m0(X)) / S0
# m0(X) = g^-1(X gamma): modelo de desenlace (logístico o Poisson, enlace canónico) ajustado en los
# controles con desenlace observado, ponderado por w; mismas columnas X que el PS.
# Ecuaciones apiladas: psi_beta (PS), psi_gamma = w (1-T) R X (Y - m0), psi_a = w T R (m0 - a),
#   psi_b = w (1-T) o R (Y - m0 - b), psi_mu1.
# Derivadas: d psi_gamma/d gamma' = -Bg, Bg = sum w(1-T)R m0' X X' ; d psi_a/d gamma' = Ga' =
#   sum w T R m0' X' ; d psi_b/d gamma' = -Gb', Gb = sum w(1-T) o R m0' X ; d psi_b/d beta' = Hb',
#   Hb = sum w(1-T) o R (Y - m0 - b) X ; m0' = dm0/deta (m0(1-m0) logístico; m0 Poisson).
# IF_a = [psi_a + Ga' Bg^-1 psi_gamma]/S1 ;  IF_b = [psi_b - Gb' Bg^-1 psi_gamma + Hb' A^-1 psi_beta]/S0
# Z = matriz de diseño del modelo de desenlace (por defecto, la del PS). firth = TRUE ajusta el
# modelo logístico con reducción de sesgo (brglm2, type = "AS_mean"; Firth 1993). La IF usa el
# pan (bread) de la verosimilitud: la corrección de Firth es O(1) frente a la puntuación O(n), así que
# la IF apilada es asintóticamente la misma (primer orden) que con ML.
aipw_if <- function(X, Tt, w, beta, y, count = FALSE, Z = X, firth = FALSE) {
  e <- as.vector(expit(X %*% beta)); o <- e / (1 - e)
  R <- as.numeric(!is.na(y)); yy <- ifelse(is.na(y), 0, y)
  fam <- if (count) poisson() else binomial()
  ctl <- Tt == 0 & R == 1
  Xc <- Z[ctl, , drop = FALSE]
  q <- qr(Xc); keep <- sort(q$pivot[seq_len(q$rank)])
  Xg <- Z[, keep, drop = FALSE]
  if (firth && !count) {
    f <- suppressWarnings(brglm2::brglmFit(Xg[ctl, , drop = FALSE], yy[ctl], weights = w[ctl], family = fam,
                                           control = brglm2::brglmControl(type = "AS_mean", maxit = 500)))
  } else {
    f <- suppressWarnings(glm.fit(Xg[ctl, , drop = FALSE], yy[ctl], weights = w[ctl], family = fam,
                                  control = glm.control(epsilon = 1e-10, maxit = 200)))
  }
  g <- f$coefficients; g[is.na(g)] <- 0
  eta <- as.vector(Xg %*% g); m0 <- fam$linkinv(eta); m0p <- fam$mu.eta(eta)
  S1 <- sum(w * Tt * R); S0 <- sum(w * (1 - Tt) * o * R)
  mu1 <- sum(w * Tt * R * yy) / S1
  a <- sum(w * Tt * R * m0) / S1
  b <- sum(w * (1 - Tt) * o * R * (yy - m0)) / S0
  psi1 <- w * Tt * R * (yy - mu1)
  psia <- w * Tt * R * (m0 - a)
  psib_ <- w * (1 - Tt) * o * R * (yy - m0 - b)
  psig <- Xg * (w * (1 - Tt) * R * (yy - m0))
  psibeta <- X * (w * (Tt - e))
  Bg <- crossprod(Xg * (w * (1 - Tt) * R * m0p), Xg)
  Ga <- colSums(Xg * (w * Tt * R * m0p)); Gb <- colSums(Xg * (w * (1 - Tt) * o * R * m0p))
  Hb <- colSums(X * psib_)
  A <- crossprod(X * (w * e * (1 - e)), X)
  sol <- function(M, v) tryCatch(solve(M, v), error = function(err) MASS::ginv(M) %*% v)
  ca <- as.vector(psig %*% sol(Bg, Ga)); cb <- as.vector(psig %*% sol(Bg, Gb))
  cbeta <- as.vector(psibeta %*% solve(A, Hb))
  IF_mu0 <- (psia + ca) / S1 + (psib_ - cb + cbeta) / S0
  list(mu1 = mu1, mu0 = a + b, converged = isTRUE(f$converged), max_fitted = max(m0[ctl]), m0 = m0, n_par = ncol(Xg),
       min_events = if (count) NA else min(sum(yy[ctl] == 1), sum(yy[ctl] == 0)),
       z = ifelse(Tt == 1, m0, yy - m0) * ifelse(R == 1, 1, NA),
       IF = cbind(mu1 = psi1 / S1, mu0 = IF_mu0),
       IF_naive = cbind(mu1 = psi1 / S1, mu0 = psia / S1 + psib_ / S0))
}

# E-value (VanderWeele & Ding 2017) para una razón de riesgos y el límite del IC más cercano a 1.
evalue_rr <- function(rr, lo, hi) {
  ev <- function(r) { r <- ifelse(r < 1, 1 / r, r); r + sqrt(r * (r - 1)) }
  lim <- ifelse(rr >= 1, lo, hi)
  ev_ci <- ifelse((rr >= 1 & lo <= 1) | (rr < 1 & hi >= 1), 1, ev(lim))
  cbind(evalue_point = ev(rr), evalue_ci = ev_ci)
}
