# analysis_v2 — paso 8b: diagnóstico de la discrepancia AIPW vs IPW (F2-07 i), primera imputación.
# Para cada desenlace y periodo: eventos por parámetro (EPV) del modelo de desenlace en los controles
# y desbalance del puntaje pronóstico m0(X) entre tratadas y controles reponderados (la diferencia
# AIPW - IPW en mu0 es exactamente media_T(m0) - media_Cw(m0)).
source(here::here("analysis_v2", "R", "00_setup.R"))
source(here("analysis_v2", "R", "mest_functions.R"))
source(here("analysis_v2", "R", "m1_data.R"))
suppressPackageStartupMessages({ library(rms); library(mice) })
dat <- build_m1(load_lb(), 12)
out <- map_dfr(c("2016-2019", "2020-2022"), function(per) {
  d <- dat %>% filter(period == per) %>% droplevels()
  if (any(d$reduced)) { ci <- complete(readRDS(file.path(DATA_DIR, paste0("mice_m1_", per, ".rds"))), 1); d$etnia <- ci$etnia; d$ocup <- ci$ocup }
  X <- model.matrix(PS_F, data = d); q <- qr(X); X <- X[, sort(q$pivot[seq_len(q$rank)]), drop = FALSE]
  e <- as.vector(expit(X %*% fit_ps(X, d$tto, d$wgn_fin))); o <- e / (1 - e)
  map_dfr(MAIN_Y, function(k) {
    y <- d[[k]]; R <- !is.na(y); ctl <- d$tto == 0 & R; cnt <- k == "y_anc_num"
    f <- suppressWarnings(glm.fit(X[ctl, ], y[ctl], weights = d$wgn_fin[ctl], family = if (cnt) poisson() else binomial()))
    m0 <- as.vector((if (cnt) poisson() else binomial())$linkinv(X %*% ifelse(is.na(f$coefficients), 0, f$coefficients)))
    tr <- d$tto == 1 & R; wc <- d$wgn_fin[ctl] * o[ctl]
    m_t <- weighted.mean(m0[tr], d$wgn_fin[tr]); m_cw <- weighted.mean(m0[ctl], wc)
    sd_t <- sqrt(weighted.mean((m0[tr] - m_t)^2, d$wgn_fin[tr]))
    ev <- if (cnt) NA else min(sum(y[ctl] == 1), sum(y[ctl] == 0))
    tibble(period = per, outcome = sub("^y_", "", k), n_controls = sum(ctl), parameters = ncol(X),
           min_events_controls = ev, EPV = ev / ncol(X), converged = f$converged,
           mean_m0_treated = m_t, mean_m0_weighted_controls = m_cw, prognostic_SMD = (m_t - m_cw) / sd_t,
           aipw_minus_ipw_mu0 = m_t - m_cw)
  })
})
write_csv(out, file.path(RES_DIR, "aipw_diagnostics.csv"))
print(as.data.frame(out %>% mutate(across(where(is.numeric), ~ signif(.x, 3)))))
