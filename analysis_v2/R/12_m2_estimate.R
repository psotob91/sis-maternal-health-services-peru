# analysis_v2 — paso 12: M2 (análisis principal, C-10) = M1 + región natural en el PS, con el PS final
# elegido en la etapa de diseño ciega al desenlace (11_m2_design.R, m2_design_summary.csv).
# IPW + M-estimation (IF apilada PS + Hájek, diseño completo PSU/estratos) + IM m = 5 (mice con región
# natural) + Rubin. Validación (a): H = 0 con diseño analítico == svyglm naive.
# Sensibilidades sobre M2: (a) excluye cuestionario reducido; (b) indicador de faltante; AIPW completo,
# parsimonioso, completo + Firth, parsimonioso + Firth; entropy balancing (con región natural);
# hijos <= 24 meses (reimputación m = 5); C4b; C7/C8; C2a; C2c; E-values. M1 (PS preespecificado)
# se toma de m1_mest.csv (06_mest.R). SMD pronóstico por esquema de pesos.
# Salidas: results_v2/m2_mest.csv, m2_validation.csv, m2_prognostic_smd.csv, m2_rules.csv,
#          sessioninfo_m2.txt

source(here::here("analysis_v2", "R", "00_setup.R"))
source(here("analysis_v2", "R", "mest_functions.R"))
source(here("analysis_v2", "R", "m1_data.R"))
suppressPackageStartupMessages({ library(survey); library(rms); library(mice); library(WeightIt) })
M_USE <- 5
set.seed(SEED)

# ---- PS final de M2 (de la etapa de diseño) -------------------------------------------------
CANDIDATES <- list(it0 = PS_F_M2, it1 = update(PS_F_M2, . ~ . + macro:area),
                   it2 = update(PS_F_M2, . ~ . + macro:area + region:area))
dsum <- read_csv(file.path(RES_DIR, "m2_design_summary.csv"), show_col_types = FALSE)
final_it <- unique(dsum$iteration[dsum$final])
stopifnot(length(final_it) == 1)
PS_M2 <- CANDIDATES[[final_it]]
extra <- setdiff(attr(terms(PS_M2), "term.labels"), attr(terms(PS_F), "term.labels"))
EBAL_F2 <- reformulate(c("edad", "I(edad^2)", "wealth_rank", "I(wealth_rank^2)", "region", "area", "educ", "ocup",
                         "etnia", "marital", "yearf", "ch_tipo_nac", "parity3", "ch_sex", extra), response = "tto")
swap_wealth <- function(f, new) {
  tl <- attr(terms(f), "term.labels"); stopifnot("rcs(wealth_rank, 5)" %in% tl)
  reformulate(c(setdiff(tl, "rcs(wealth_rank, 5)"), new), response = "tto")
}
PS_M2_Z <- swap_wealth(PS_M2, "rcs(wealth_z, 5)")
PS_M2_Q <- swap_wealth(PS_M2, "factor(wealth_q)")
PARS_F <- ~ macro + edad + wealth_rank + educ + parity3 + area + yearf + etnia + ocup + marital + ch_tipo_nac + ch_sex
message("PS M2 (", final_it, "): ", paste(deparse(PS_M2), collapse = " "))
message("C2a: ", paste(deparse(PS_M2_Z), collapse = " ")); message("C2c: ", paste(deparse(PS_M2_Q), collapse = " "))
stopifnot(!identical(PS_M2_Z, PS_M2), !identical(PS_M2_Q, PS_M2))

ALL_Y <- c(MAIN_Y, "y_anc1_c7", "y_anc4_c7", "y_anc6_c7", "y_pn2_c8", "y_pn7_c8", "y_pn30_c8", "y_fac_alt", "y_facsk_alt")
shreg <- read_shregion()
lb <- load_lb()
frame <- build_frame()

impute_m2 <- function(d, m, seed) {
  v <- d %>% mutate(lw = log(wgn_fin)) %>%
    select(tto, edad, region, area, macro, educ, ocup, etnia, wealth_rank, marital, yearf, ch_tipo_nac,
           parity3, ch_sex, lw, y_anc_num, y_anc6, y_parto, y_fac, y_pn7, y_pn7_c8, y_anc4_c7)
  meth <- make.method(v); meth["etnia"] <- "polyreg"; meth["ocup"] <- "logreg"
  for (k in c("y_anc6", "y_parto", "y_fac", "y_pn7", "y_pn7_c8", "y_anc4_c7")) {
    v[[k]] <- factor(v[[k]]); meth[k] <- if (any(is.na(v[[k]]))) "logreg" else ""
  }
  meth["y_anc_num"] <- if (any(is.na(v$y_anc_num))) "pmm" else ""
  mice(v, m = m, method = meth, maxit = 15, printFlag = FALSE, seed = seed)
}
get_sets <- function(d, per, age) {
  if (!any(d$reduced)) return(list(d))
  f <- file.path(DATA_DIR, paste0("mice_m2", if (age == 12) "" else paste0("_age", age), "_", per, ".rds"))
  imp <- if (file.exists(f)) readRDS(f) else { i <- impute_m2(d, M_USE, SEED); saveRDS(i, f); i }
  stopifnot(nrow(complete(imp, 1)) == nrow(d))
  map(seq_len(M_USE), function(i) { ci <- complete(imp, i)
    stopifnot(all(ci$tto == d$tto), all(ci$etnia[!is.na(d$etnia)] == d$etnia[!is.na(d$etnia)]))
    dd <- d; dd$etnia <- ci$etnia; dd$ocup <- ci$ocup; dd })
}
fct_missing_level <- function(f) { if (!anyNA(f)) return(f); f <- addNA(f); levels(f)[is.na(levels(f))] <- "Faltante"; f }
naive_svyglm <- function(d, w, yv) {
  d$w_ <- w
  des <- svydesign(ids = ~suppsu, strata = ~supstrata, weights = ~w_, data = d)
  cnt <- yv == "y_anc_num"
  fit <- svyglm(as.formula(paste(yv, "~ tto")), design = des, family = if (cnt) quasipoisson() else quasibinomial())
  b <- coef(fit); V <- vcov(fit); inv <- if (cnt) exp else plogis; dv <- if (cnt) exp else function(e) plogis(e) * (1 - plogis(e))
  e0 <- b[[1]]; e1 <- b[[1]] + b[[2]]; g <- c(dv(e1) - dv(e0), dv(e1))
  c(rd = inv(e1) - inv(e0), se = sqrt(drop(t(g) %*% V %*% g)))
}
smd1 <- function(m0, Tt, w, R) {
  tr <- Tt == 1 & R; ct <- Tt == 0 & R
  mt <- weighted.mean(m0[tr], w[tr]); mc <- weighted.mean(m0[ct], w[ct])
  (mt - mc) / sqrt(weighted.mean((m0[tr] - mt)^2, w[tr]))
}

# ---- una corrida ------------------------------------------------------------------------------
run_set <- function(dd, fml, outcomes, des_full, idx, extras = FALSE, validate = FALSE) {
  X <- model.matrix(fml, data = dd); q <- qr(X); X <- X[, sort(q$pivot[seq_len(q$rank)]), drop = FALSE]
  beta <- fit_ps(X, dd$tto, dd$wgn_fin)
  e <- as.vector(expit(X %*% beta)); w_ipw <- dd$wgn_fin * if_else(dd$tto == 1, 1, e / (1 - e))
  des_an <- svydesign(ids = ~suppsu, strata = ~supstrata, weights = ~wgn_fin, data = dd)
  out <- list(); diag <- list()
  add <- function(est, k, f, des = des_full, ix = idx, df_com = degf(des_full)) {
    s <- contrasts_from(f$mu1, f$mu0, design_vcov(f$IF, des, ix))
    out[[length(out) + 1]] <<- tibble(estimator = est, outcome = k, mu1 = f$mu1, mu0 = f$mu0, rd = f$mu1 - f$mu0,
                                      lrr = log(f$mu1 / f$mu0), se_rd = s[["se_rd"]], se_lrr = s[["se_lrr"]], df_com = df_com,
                                      n_y = sum(!is.na(dd[[k]])), converged = f$converged %||% NA)
  }
  for (k in outcomes) {
    f <- ipw_if(X, dd$tto, dd$wgn_fin, beta, dd[[k]])
    add("IPW", k, f)
    sn <- contrasts_from(f$mu1, f$mu0, design_vcov(f$IF_naive, des_an, seq_len(nrow(dd))))
    out[[length(out)]]$se_rd_naive <- sn[["se_rd"]]; out[[length(out)]]$se_lrr_naive <- sn[["se_lrr"]]
    if (validate && k %in% MAIN_Y) {
      v <- naive_svyglm(dd, w_ipw, k)
      out[[length(out)]]$rd_svyglm <- v[["rd"]]; out[[length(out)]]$se_svyglm <- v[["se"]]
    }
  }
  if (extras) {
    Z <- model.matrix(PARS_F, data = dd)
    W <- weightit(EBAL_F2, data = dd, method = "ebal", estimand = "ATT", s.weights = "wgn_fin")
    w_ebal <- W$weights * dd$wgn_fin
    for (k in MAIN_Y) {
      y <- dd[[k]]; cnt <- k == "y_anc_num"; R <- !is.na(y)
      fits <- list("AIPW completo" = aipw_if(X, dd$tto, dd$wgn_fin, beta, y, count = cnt),
                   "AIPW parsimonioso" = aipw_if(X, dd$tto, dd$wgn_fin, beta, y, count = cnt, Z = Z),
                   "AIPW completo + Firth" = aipw_if(X, dd$tto, dd$wgn_fin, beta, y, count = cnt, firth = TRUE),
                   "AIPW parsimonioso + Firth" = aipw_if(X, dd$tto, dd$wgn_fin, beta, y, count = cnt, Z = Z, firth = TRUE))
      for (nm in names(fits)) add(nm, k, fits[[nm]])
      dk <- dd; dk$yy <- y
      Wk <- if (any(!R)) { dk <- dk[R, ]; weightit(EBAL_F2, data = dk, method = "ebal", estimand = "ATT", s.weights = "wgn_fin") } else W
      g <- glm_weightit(yy ~ tto, data = dk, family = if (cnt) quasipoisson else quasibinomial, weightit = Wk, cluster = ~suppsu)
      b <- coef(g); V <- vcov(g); inv <- if (cnt) exp else plogis; dv <- if (cnt) exp else function(x) plogis(x) * (1 - plogis(x))
      e0 <- b[[1]]; e1 <- b[[1]] + b[[2]]; p0 <- inv(e0); p1 <- inv(e1)
      grd <- c(dv(e1) - dv(e0), dv(e1)); glr <- c(dv(e1) / p1 - dv(e0) / p0, dv(e1) / p1)
      out[[length(out) + 1]] <- tibble(estimator = "Entropy balancing", outcome = k, mu1 = p1, mu0 = p0, rd = p1 - p0,
                                       lrr = log(p1 / p0), se_rd = sqrt(drop(t(grd) %*% V %*% grd)),
                                       se_lrr = sqrt(drop(t(glr) %*% V %*% glr)), df_com = length(unique(dk$suppsu)) - 1,
                                       n_y = nrow(dk), converged = NA)
      for (pm in c("AIPW completo", "AIPW completo + Firth", "AIPW parsimonioso"))
        diag[[length(diag) + 1]] <- tibble(outcome = k, prognostic_model = pm,
                                           smd_ipw_weights = smd1(fits[[pm]]$m0, dd$tto, w_ipw, R),
                                           smd_ebal_weights = smd1(fits[[pm]]$m0, dd$tto, w_ebal, R),
                                           epv = fits[[pm]]$min_events / fits[[pm]]$n_par)
    }
  }
  list(res = bind_rows(out) %>% mutate(n = nrow(dd), n_tratados = sum(dd$tto == 1), n_controles = sum(dd$tto == 0),
                                       ess_controles = sum(w_ipw[dd$tto == 0])^2 / sum(w_ipw[dd$tto == 0]^2)),
       diag = bind_rows(diag))
}

pool <- function(r) r %>% group_by(estimator, outcome) %>% group_modify(function(x, ...) {
  m <- rubin(x$rd, x$se_rd, x$df_com[1]); l <- rubin(x$lrr, x$se_lrr, x$df_com[1])
  nv <- if ("se_rd_naive" %in% names(x) && !all(is.na(x$se_rd_naive))) rubin(x$rd, x$se_rd_naive, x$df_com[1]) else c(se = NA, df = NA)
  tq <- function(z) qt(.975, z[["df"]])
  tibble(n = mean(x$n), n_tratados = mean(x$n_tratados), n_controles = mean(x$n_controles), n_y = mean(x$n_y),
         ess_controles = mean(x$ess_controles), mu0 = mean(x$mu0), mu1 = mean(x$mu1), rd = m[["est"]],
         se_naive = nv[["se"]], se_mest = m[["se"]], ratio_se_mest_naive = m[["se"]] / nv[["se"]], df = m[["df"]], fmi = m[["fmi"]],
         rd_lo = m[["est"]] - tq(m) * m[["se"]], rd_hi = m[["est"]] + tq(m) * m[["se"]],
         p = 2 * pt(-abs(m[["est"]] / m[["se"]]), m[["df"]]),
         rr = exp(l[["est"]]), rr_lo = exp(l[["est"]] - tq(l) * l[["se"]]), rr_hi = exp(l[["est"]] + tq(l) * l[["se"]]),
         all_converged = all(x$converged %in% c(TRUE, NA)))
}) %>% ungroup()

# ---- corridas -----------------------------------------------------------------------------------
results <- list(); vals <- list(); diags <- list()
for (per in c("2016-2019", "2020-2022")) {
  fr <- frame %>% filter(period == per)
  des_full <- svydesign(ids = ~suppsu, strata = ~supstrata, weights = ~wt, data = fr)
  key <- paste(fr$year, fr$caseid)
  idx_of <- function(dd) { i <- match(paste(dd$year, dd$caseid), key); stopifnot(!anyNA(i)); i }
  d12 <- add_macro(build_m1(lb, 12), shreg) %>% filter(period == per) %>% droplevels()
  d24 <- add_macro(build_m1(lb, 24), shreg) %>% filter(period == per) %>% droplevels()
  s12 <- get_sets(d12, per, 12)
  specs <- list(
    list(name = "M2 (principal)", sets = s12, fml = PS_M2, y = ALL_Y, extras = TRUE, validate = TRUE),
    list(name = "Sens. a: excluye cuestionario reducido", sets = list(d12 %>% filter(!reduced) %>% droplevels()), fml = PS_M2, y = MAIN_Y),
    list(name = "Sens. b: indicador de faltante", sets = list(d12 %>% mutate(etnia = fct_missing_level(etnia), ocup = fct_missing_level(ocup))), fml = PS_M2, y = MAIN_Y),
    list(name = "Sens. C2a: riqueza v191 reescalado", sets = s12, fml = PS_M2_Z, y = MAIN_Y),
    list(name = "Sens. C2c: riqueza quintil v190", sets = s12, fml = PS_M2_Q, y = MAIN_Y),
    list(name = "Sens. hijos <= 24 meses", sets = get_sets(d24, per, 24), fml = PS_M2, y = MAIN_Y))
  for (s in specs) {
    message(per, " | ", s$name)
    rr <- imap(s$sets, function(dd, i) { r <- run_set(dd, s$fml, s$y, des_full, idx_of(dd), extras = isTRUE(s$extras),
                                                     validate = isTRUE(s$validate))
      r$res$imp <- i; if (nrow(r$diag)) r$diag$imp <- i; r })
    res <- bind_rows(map(rr, "res"))
    if (isTRUE(s$validate)) vals[[per]] <- res %>% filter(estimator == "IPW", outcome %in% MAIN_Y) %>% mutate(period = per)
    if (isTRUE(s$extras)) diags[[per]] <- bind_rows(map(rr, "diag")) %>% group_by(outcome, prognostic_model) %>%
      summarise(across(c(smd_ipw_weights, smd_ebal_weights, epv), mean), .groups = "drop") %>% mutate(period = per)
    results[[paste(per, s$name)]] <- pool(res) %>% mutate(analysis = s$name, period = per, m = length(s$sets))
  }
}

res <- bind_rows(results) %>%
  mutate(construct = case_when(str_detect(outcome, "_c7$|_c8$") ~ "C7/C8",
                               str_detect(outcome, "_alt$") ~ "C4b: consultorio privado no institucional",
                               TRUE ~ "Mantenido"),
         outcome = str_remove(outcome, "^y_") %>% str_remove("_c7$|_c8$|_alt$"),
         analysis = if_else(analysis == "M2 (principal)" & estimator != "IPW", paste0("Sens. ", estimator), analysis)) %>%
  select(analysis, estimator, period, construct, outcome, everything())

# E-values del principal
mn <- res %>% filter(analysis == "M2 (principal)", construct == "Mantenido")
ev <- evalue_rr(mn$rr, mn$rr_lo, mn$rr_hi)
res <- res %>% left_join(mn %>% transmute(analysis, period, construct, outcome, evalue_point = ev[, 1], evalue_ci = ev[, 2]),
                         by = c("analysis", "period", "construct", "outcome"))
write_csv(res, file.path(RES_DIR, "m2_mest.csv"))

# validación (a)
va <- bind_rows(vals) %>% mutate(d_rd = abs(rd - rd_svyglm), rel_se = abs(se_rd_naive - se_svyglm) / se_svyglm)
val <- tibble(check = c("(a) max abs diff RD, H=0 vs svyglm", "(a) max rel diff SE, H=0 vs svyglm"),
              value = c(max(va$d_rd), max(va$rel_se)))
write_csv(val, file.path(RES_DIR, "m2_validation.csv"))
if (max(va$rel_se) > 1e-6) stop("Validación (a) de M2 FALLA")
write_csv(bind_rows(diags) %>% mutate(outcome = str_remove(outcome, "^y_")), file.path(RES_DIR, "m2_prognostic_smd.csv"))

# reglas R1-R3 (§11.1) sobre M2
ref <- res %>% filter(analysis == "M2 (principal)", construct == "Mantenido") %>% select(period, outcome, rd_ipw = rd, se_ipw = se_mest)
alt <- res %>% filter(analysis %in% paste0("Sens. ", c("AIPW parsimonioso", "AIPW completo + Firth", "AIPW parsimonioso + Firth", "Entropy balancing"))) %>%
  left_join(ref, by = c("period", "outcome")) %>%
  mutate(dev_se = (rd - rd_ipw) / se_ipw, near_ipw = abs(rd - rd_ipw) < 0.5 * se_ipw, near_zero = abs(rd) < 0.5 * se_ipw,
         ci0 = rd_lo <= 0 & rd_hi >= 0)
rules <- alt %>% group_by(period, outcome) %>%
  summarise(all_near_ipw = all(near_ipw), any_zero_or_ci0 = any(near_zero | ci0), max_abs_dev_se = max(abs(dev_se)),
            rd_min = min(rd), rd_max = max(rd), .groups = "drop") %>%
  mutate(rule = case_when(any_zero_or_ci0 ~ "R2", all_near_ipw ~ "R1", TRUE ~ "R3"))
write_csv(rules, file.path(RES_DIR, "m2_rules.csv"))
writeLines(c(paste("PS M2 final:", final_it, paste(deparse(PS_M2), collapse = " ")), capture.output(sessionInfo())),
           file.path(RES_DIR, "sessioninfo_m2.txt"))
print(val); message("Hecho M2")
