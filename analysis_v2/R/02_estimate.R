# analysis_v2 — paso 2: escenarios S0 (réplica v1) y correcciones C1-C8 una a una y juntas.
#
# Estimador (igual que v1): PS por regresión logística ponderada por el peso muestral v1
# (wgn_fin; equivale a WeightIt method = "glm", s.weights = "wgn_fin"); pesos ATT 1 (SIS) y
# e/(1-e) (sin seguro) x wgn_fin; medias de Hájek por brazo = svyglm(y ~ tto) saturado;
# RD y RR (razón de medias para nº de visitas) por método delta; EE por linealización de
# Taylor del diseño (PSU = año-v021, estratos año-estrato, lonely.psu = "adjust") con los
# pesos tratados como FIJOS (sin incorporar la estimación del PS; la M-estimation queda para
# la fase siguiente). `stabilize` de v1 multiplica cada brazo por una constante: no cambia
# Hájek ni su varianza, por eso no se usa.
#
# Supuestos verificados en el código: casos completos por desenlace (como svyglm en v1);
# covariables completas en la muestra (si no, se reporta y se excluye).

source(here::here("analysis_v2", "R", "00_setup.R"))
suppressPackageStartupMessages({ library(survey); library(rms) })

lb <- readRDS(file.path(DATA_DIR, "last_births.rds")) %>%
  mutate(period = if_else(year <= 2019, "2016-2019", "2020-2022"))

# ---- escenarios -------------------------------------------------------------------------
base <- list(etnia = "v1", wealth = "v1", parity = "v1", m15 = "v1", dead = FALSE,
             strata = "v1", anc = "v1", pn = "newborn", reduced = FALSE)
mk <- function(...) modifyList(base, list(...))
SCEN <- list(
  S0          = mk(),
  C1_etnia    = mk(etnia = "code"),
  C2a_v191res = mk(wealth = "z"),
  C2b_rank    = mk(wealth = "rank"),
  C2c_v190    = mk(wealth = "q"),
  C3_paridad  = mk(parity = "bord"),
  C4_m15      = mk(m15 = "code"),
  C4b_m15_32  = mk(m15 = "code32"),
  C5_fallec   = mk(dead = TRUE),
  C6_estrato  = mk(strata = "c6"),
  C7_apn_cal  = mk(anc = "c7"),
  C8_pn_madre = mk(pn = "c8"),
  S_all       = mk(etnia = "code", wealth = "rank", parity = "bord", m15 = "code", dead = TRUE),
  S_all_v191res = mk(etnia = "code", wealth = "z", parity = "bord", m15 = "code", dead = TRUE),
  S_all_v190  = mk(etnia = "code", wealth = "q", parity = "bord", m15 = "code", dead = TRUE),
  S_all_C7C8  = mk(etnia = "code", wealth = "rank", parity = "bord", m15 = "code", dead = TRUE,
                   anc = "c7", pn = "c8"),
  # exploratorio (hallazgo nuevo): mujeres con cuestionario reducido 2020-2021 (sin v131/v731)
  # retenidas con categoría "Faltante" en etnia y ocupación (indicador de faltante en el PS)
  S_all_C9    = mk(etnia = "code", wealth = "rank", parity = "bord", m15 = "code", dead = TRUE,
                   reduced = TRUE)
)

OUT_LAB <- c(anc1 = "APN >=1", anc4 = "APN >=4", anc6 = "APN >=6", anc_num = "N visitas APN",
             parto = "Parto personal calificado", fac = "Parto institucional",
             facsk = "Parto institucional + calificado", pn2 = "Control postnatal <=2 d",
             pn7 = "Control postnatal <=7 d", pn30 = "Control postnatal <=30 d")

build <- function(o, per) {
  d <- lb %>% filter(period == per, v015 == 1, edadg_v1 == "15-49", !is.na(tto_v1))
  d <- if (o$etnia == "v1") filter(d, !is.na(etnia_v1), etnia_v1 != "Extranjero") %>% mutate(etnia = etnia_v1)
       else if (o$reduced) filter(d, is.na(etnia_c) | etnia_c != "Extranjera") %>%
         mutate(etnia = coalesce(etnia_c, "Faltante"), ocup_v1 = coalesce(ocup_v1, "Faltante"))
       else filter(d, !is.na(etnia_c), etnia_c != "Extranjera") %>% mutate(etnia = etnia_c)
  d <- if (o$dead) filter(d, !is.na(age_m_all), age_m_all <= 12) else filter(d, !is.na(age_m_v1), age_m_v1 <= 12)
  d <- d %>% mutate(
    tto = tto_v1, edad = v012, area = area_v1, educ = educ_v1, ocup = ocup_v1, marital = marital_v1,
    ch_tipo_nac = tipo_c, ch_sex = sex_c, ch_num_nac = numnac_c, year = factor(year),
    wealth = switch(o$wealth, v1 = wealth_v1, z = wealth_z, rank = wealth_rank, q = NA_real_),
    strata = if (o$strata == "c6") strata_c6 else supstrata,
    y_anc1 = if (o$anc == "c7") anc1_c7 else anc1_v1,
    y_anc4 = if (o$anc == "c7") anc4_c7 else anc4_v1,
    y_anc6 = if (o$anc == "c7") anc6_c7 else anc6_v1,
    y_anc_num = anc_num_v1, y_parto = parto_v1,
    y_fac = switch(o$m15, v1 = fac_v1, code = fac_c4, code32 = fac_c4b),
    y_facsk = switch(o$m15, v1 = facsk_v1, code = facsk_c4, code32 = facsk_c4b),
    y_pn2 = if (o$pn == "c8") pn2_c8 else pn2_v1,
    y_pn7 = if (o$pn == "c8") pn7_c8 else pn7_v1,
    y_pn30 = if (o$pn == "c8") pn30_c8 else pn30_v1)
  d
}

ps_formula <- function(o) {
  w <- switch(o$wealth, q = "wealth_q", "rcs(wealth, 5)")
  p <- if (o$parity == "bord") "parity3" else "ch_num_nac"
  as.formula(paste("tto ~ rcs(edad, 5) + region + area + educ + ocup + etnia +", w,
                   "+ marital + year + ch_tipo_nac +", p, "+ ch_sex"))
}

# weighted SMD (ATT convention: SD of the treated, survey-weighted)
smd_tab <- function(X, tto, w) {
  apply(X, 2, function(x) {
    m1 <- weighted.mean(x[tto == 1], w[tto == 1]); m0 <- weighted.mean(x[tto == 0], w[tto == 0])
    s1 <- sqrt(sum(w[tto == 1] * (x[tto == 1] - m1)^2) / sum(w[tto == 1]))
    if (is.na(s1) || s1 == 0) NA_real_ else (m1 - m0) / s1   # NA: variable with missing (C9)
  })
}
dummies <- function(d, vars) {
  do.call(cbind, lapply(vars, function(v) {
    x <- d[[v]]
    if (is.numeric(x)) { m <- matrix(x, ncol = 1, dimnames = list(NULL, v)); return(m) }
    x <- factor(x); m <- sapply(levels(x), function(l) as.numeric(x == l))
    m <- matrix(m, nrow = nrow(d)); colnames(m) <- paste0(v, "_", levels(x)); m
  }))
}
REF_VARS <- c("edad", "wealth_rank", "wealth_q", "etnia_c", "parity3", "region", "area", "educ",
              "ocup", "marital", "year", "ch_tipo_nac", "ch_sex")

est_one <- function(des, yv, count) {
  f <- as.formula(paste(yv, "~ tto"))
  fam <- if (count) quasipoisson() else quasibinomial()
  fit <- svyglm(f, design = des, family = fam)
  b <- coef(fit); V <- vcov(fit)
  inv <- if (count) exp else plogis
  dinv <- if (count) function(e) exp(e) else function(e) plogis(e) * (1 - plogis(e))
  e0 <- b[1]; e1 <- b[1] + b[2]
  p0 <- inv(e0); p1 <- inv(e1)
  g_rd <- c(dinv(e1) - dinv(e0), dinv(e1))
  g_lrr <- c(dinv(e1) / p1 - dinv(e0) / p0, dinv(e1) / p1)
  se_rd <- sqrt(drop(t(g_rd) %*% V %*% g_rd)); se_lrr <- sqrt(drop(t(g_lrr) %*% V %*% g_lrr))
  se0 <- dinv(e0) * sqrt(V[1, 1]); g1 <- c(dinv(e1), dinv(e1)); se1 <- sqrt(drop(t(g1) %*% V %*% g1))
  rd <- p1 - p0; lrr <- log(p1 / p0)
  tibble(n_y = nrow(model.frame(fit)), po0 = p0, po0_lo = p0 - 1.96 * se0, po0_hi = p0 + 1.96 * se0,
         po1 = p1, po1_lo = p1 - 1.96 * se1, po1_hi = p1 + 1.96 * se1,
         rd = rd, rd_se = se_rd, rd_lo = rd - 1.96 * se_rd, rd_hi = rd + 1.96 * se_rd,
         rr = exp(lrr), rr_lo = exp(lrr - 1.96 * se_lrr), rr_hi = exp(lrr + 1.96 * se_lrr))
}

run_scen <- function(name, o, per) {
  d <- build(o, per)
  fml <- ps_formula(o)
  cov_vars <- all.vars(fml)[-1]
  cc <- complete.cases(d[, cov_vars])
  n_cov_na <- sum(!cc); d <- d[cc, ]
  ps_fit <- suppressWarnings(glm(fml, data = d, weights = wgn_fin, family = quasibinomial()))
  e <- fitted(ps_fit)
  d$att <- if_else(d$tto == 1, 1, e / (1 - e))
  d$w <- d$wgn_fin * d$att
  # diagnostics
  wc <- d$w[d$tto == 0]
  ess_c <- sum(wc)^2 / sum(wc^2)
  own_vars <- setdiff(cov_vars, character(0))
  Xo <- dummies(d, own_vars); Xr <- dummies(d, REF_VARS)
  smd_own <- smd_tab(Xo, d$tto, d$w); smd_ref <- smd_tab(Xr, d$tto, d$w)
  smd_ref_raw <- smd_tab(Xr, d$tto, d$wgn_fin)
  s1819 <- d$year %in% c("2018", "2019")
  smd_wr_1819 <- if (any(s1819)) smd_tab(matrix(d$wealth_rank[s1819], ncol = 1), d$tto[s1819], d$w[s1819]) else NA
  diag <- tibble(scenario = name, period = per, n = nrow(d), n_tratados = sum(d$tto == 1),
                 n_controles = sum(d$tto == 0), n_cov_na = n_cov_na,
                 ps_min = min(e), ps_max = max(e), ess_controles = ess_c,
                 w_att_max = max(d$att[d$tto == 0]), w_ctrl_max_rel = max(wc) / mean(wc),
                 smd_max_own = max(abs(smd_own), na.rm = TRUE),
                 smd_max_own_var = names(which.max(abs(smd_own))),
                 smd_max_ref = max(abs(smd_ref), na.rm = TRUE),
                 smd_max_ref_var = names(which.max(abs(smd_ref))),
                 smd_max_ref_unweighted = max(abs(smd_ref_raw), na.rm = TRUE),
                 smd_wealthrank_2018_19 = as.numeric(smd_wr_1819),
                 smd_wealthrank_all = unname(smd_ref["wealth_rank"]))
  des <- svydesign(ids = ~suppsu, strata = ~strata, weights = ~w, data = d)
  res <- map_dfr(names(OUT_LAB), function(k) {
    est_one(des, paste0("y_", k), count = k == "anc_num") %>%
      mutate(outcome = k, outcome_label = OUT_LAB[[k]], .before = 1)
  })
  res <- res %>% mutate(scenario = name, period = per, n = nrow(d), n_tratados = sum(d$tto == 1),
                        n_controles = sum(d$tto == 0), ess_controles = ess_c,
                        w_att_max = diag$w_att_max, w_ctrl_max_rel = diag$w_ctrl_max_rel, .before = 1)
  if (name == "S0") saveRDS(d, file.path(DATA_DIR, paste0("analytic_S0_", per, ".rds")))
  if (name == "S_all") saveRDS(d, file.path(DATA_DIR, paste0("analytic_Sall_", per, ".rds")))
  list(res = res, diag = diag)
}

set.seed(SEED)
grid <- expand_grid(scenario = names(SCEN), period = c("2016-2019", "2020-2022"))
out <- pmap(grid, function(scenario, period) { message(scenario, " ", period); run_scen(scenario, SCEN[[scenario]], period) })
res <- map_dfr(out, "res"); diag <- map_dfr(out, "diag")

write_csv(res, file.path(RES_DIR, "scenarios.csv"))
write_csv(diag, file.path(RES_DIR, "scenarios_diagnostics.csv"))
write_csv(tibble(scenario = names(SCEN), spec = map_chr(SCEN, ~ paste(names(.x), unlist(.x), sep = "=", collapse = "; "))),
          file.path(RES_DIR, "scenarios_spec.csv"))
message("Hecho: ", nrow(res), " filas")
