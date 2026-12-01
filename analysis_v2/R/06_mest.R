# analysis_v2 — paso 6: M-estimation (análisis principal) sobre la especificación M1.
# Decisiones: F2-06 (ecuaciones apiladas PS + dos medias de Hájek; funciones de influencia
# combinadas por PSU dentro de estratos con survey; SIN bootstrap) y C-08 (imputación múltiple
# principal con m = 5; PS y M-estimation anidados dentro de cada imputación; Rubin).
# Ecuaciones, derivadas y signos: ver mest_functions.R.
#
# Diseño para la varianza: base COMPLETA de mujeres con entrevista completa del periodo (REC0111,
# v015 == 1), PSU año-v021, estratos año-estrato (como v1), lonely.psu = "adjust"; IF = 0 fuera de
# la muestra analítica (corrige H07: no se eliminan filas antes de svydesign).
#
# Imputación: se usan las 5 primeras imputaciones del objeto mice m = 20 de 05_m1_naive.R (cadenas
# independientes: las 5 primeras son una imputación válida con m = 5; no se reimputa).
#
# Validación (sin bootstrap):
#   (a) con H = 0 y el diseño restringido a la muestra analítica (como 2024/05) se deben reproducir
#       exactamente los EE naive de svyglm + delta;
#   (b) verificación cruzada con WeightIt::glm_weightit(cluster = ~PSU) en 2016-2019 (sin faltantes)
#       para parto calificado, parto institucional e institucional + calificado: se compara con la
#       M-estimation propia con PSU y SIN estratos (misma estructura) y con estratos;
#   (c) jacobianos analíticos A y H frente a diferencias finitas.

source(here::here("analysis_v2", "R", "00_setup.R"))
source(here("analysis_v2", "R", "mest_functions.R"))
suppressPackageStartupMessages({ library(survey); library(rms); library(mice) })

M_USE <- 5
INEI_32 <- TRUE   # m15 = 32 institucional (definición INEI verificada, §8.2)
set.seed(SEED)

# ---- 1. muestra M1 (idéntica a 05_m1_naive.R) ---------------------------------------------
lb <- readRDS(file.path(DATA_DIR, "last_births.rds")) %>%
  mutate(period = if_else(year <= 2019, "2016-2019", "2020-2022"),
         working = case_when(v731 == 0 ~ "No trabaja", v731 %in% 1:3 ~ "Trabaja"))
samp <- lb %>% filter(midx == 1, v015 == 1, v012 >= 15, is.na(etnia_c) | etnia_c != "Extranjera",
                      !is.na(age_m_all), age_m_all <= 12, !is.na(tto_c), !is.na(v106), !is.na(v502),
                      !is.na(tipo_c), !is.na(parity3), !is.na(sex_c), !is.na(wealth_rank))
fac_main <- if (INEI_32) "fac_c4b" else "fac_c4"; fac_alt <- if (INEI_32) "fac_c4" else "fac_c4b"
dat <- samp %>% transmute(
  year, caseid, period, suppsu, supstrata, wgn_fin, tto = tto_c,
  edad = v012, region = factor(region), area = factor(area_v1), educ = factor(educ_v1),
  ocup = factor(working), etnia = factor(etnia_c, levels = c("Castellano", "Quechua", "Aymara/otras nativas")),
  wealth_rank, wealth_z, wealth_q, marital = factor(marital_v1), yearf = factor(year),
  ch_tipo_nac = factor(tipo_c), parity3, ch_sex = factor(sex_c), reduced = is.na(etnia_c) | is.na(working),
  y_anc1 = anc1_v1, y_anc4 = anc4_v1, y_anc6 = anc6_v1, y_anc_num = anc_num_v1, y_parto = parto_c,
  y_fac = .data[[fac_main]], y_facsk = .data[[sub("fac_", "facsk_", fac_main)]],
  y_pn2 = pn2_c, y_pn7 = pn7_c, y_pn30 = pn30_c,
  y_anc1_c7 = anc1_c7, y_anc4_c7 = anc4_c7, y_anc6_c7 = anc6_c7,
  y_pn2_c8 = pn2_c8, y_pn7_c8 = pn7_c8, y_pn30_c8 = pn30_c8,
  y_fac_alt = .data[[fac_alt]], y_facsk_alt = .data[[sub("fac_", "facsk_", fac_alt)]])

MAIN_Y <- c("y_anc1", "y_anc4", "y_anc6", "y_anc_num", "y_parto", "y_fac", "y_facsk", "y_pn2", "y_pn7", "y_pn30")
ALL_Y <- c(MAIN_Y, "y_anc1_c7", "y_anc4_c7", "y_anc6_c7", "y_pn2_c8", "y_pn7_c8", "y_pn30_c8", "y_fac_alt", "y_facsk_alt")
PS_RHS <- "rcs(edad, 5) + region + area + educ + ocup + etnia + %s + marital + yearf + ch_tipo_nac + parity3 + ch_sex"
PS_F  <- as.formula(paste("tto ~", sprintf(PS_RHS, "rcs(wealth_rank, 5)")))
PS_FZ <- as.formula(paste("tto ~", sprintf(PS_RHS, "rcs(wealth_z, 5)")))
PS_FQ <- as.formula(paste("tto ~", sprintf(PS_RHS, "factor(wealth_q)")))

# ---- 2. marco de diseño completo (todas las mujeres con entrevista completa) ---------------
frame <- map_dfr(YEARS, function(y) {
  w <- read_endes(y, "REC0111", c("caseid", "v005", "v015", "v021", "v022", "v024", "v025"))
  tibble(year = y, caseid = w$caseid, v015 = num(w$v015), v005 = num(w$v005), v021 = num(w$v021),
         v022_l = lab(w$v022), region = strip_acc(lab(w$v024)), v025_l = lab(w$v025))
}) %>% filter(v015 == 1, !is.na(v005)) %>%
  mutate(area_v1 = case_when(v025_l == "Rural" ~ "Rural", v025_l %in% c("Urban", "Urbana", "Urbano") ~ "Urbano"),
         suppsu = paste0(year, "-", v021),
         supstrata = paste0(year, "-", if_else(year %in% 2016:2017, paste0(region, "-", area_v1), v022_l)),
         period = if_else(year <= 2019, "2016-2019", "2020-2022"), wt = v005 / 1e6)
chk <- dat %>% select(year, caseid, s1 = suppsu, s2 = supstrata) %>%
  left_join(frame %>% select(year, caseid, suppsu, supstrata), by = c("year", "caseid"))
stopifnot(!anyNA(chk$suppsu), all(chk$s1 == chk$suppsu), all(chk$s2 == chk$supstrata))
message("Marco de diseño: ", nrow(frame), " mujeres; analíticas en el marco: ", nrow(chk))

# ---- 3. naive 2024 (svyglm + delta) para la validación (a) ----------------------------------
naive_svyglm <- function(d, w, yv) {
  d$w_ <- w
  des <- svydesign(ids = ~suppsu, strata = ~supstrata, weights = ~w_, data = d)
  count <- yv == "y_anc_num"
  fit <- svyglm(as.formula(paste(yv, "~ tto")), design = des, family = if (count) quasipoisson() else quasibinomial())
  b <- coef(fit); V <- vcov(fit)
  inv <- if (count) exp else plogis; dinv <- if (count) exp else function(e) plogis(e) * (1 - plogis(e))
  e0 <- b[[1]]; e1 <- b[[1]] + b[[2]]
  g <- c(dinv(e1) - dinv(e0), dinv(e1))
  c(rd = inv(e1) - inv(e0), se_rd = sqrt(drop(t(g) %*% V %*% g)))
}

# ---- 4. una corrida (un conjunto de datos completo) ----------------------------------------
run_one <- function(d, fml, outcomes, des_full, idx_full, validate_a = FALSE) {
  X <- model.matrix(fml, data = d)
  q <- qr(X); X <- X[, sort(q$pivot[seq_len(q$rank)]), drop = FALSE]   # quita columnas alias (p. ej. 'Faltante' repetido)
  beta <- fit_ps(X, d$tto, d$wgn_fin)
  e <- as.vector(expit(X %*% beta))
  des_an <- svydesign(ids = ~suppsu, strata = ~supstrata, weights = ~wgn_fin, data = d)
  fits <- map(outcomes, function(k) ipw_if(X, d$tto, d$wgn_fin, beta, d[[k]]))
  IFm <- do.call(cbind, map(fits, "IF")); IFn <- do.call(cbind, map(fits, "IF_naive"))
  V <- list(mest_full = design_vcov(IFm, des_full, idx_full),
            naive_full = design_vcov(IFn, des_full, idx_full),
            mest_an = design_vcov(IFm, des_an, seq_len(nrow(d))),
            naive_an = design_vcov(IFn, des_an, seq_len(nrow(d))))
  out <- imap_dfr(outcomes, function(k, j) {
    f <- fits[[j]]; ii <- (2 * j - 1):(2 * j)
    se <- map(V, ~ contrasts_from(f$mu1, f$mu0, .x[ii, ii]))
    tibble(outcome = k, mu1 = f$mu1, mu0 = f$mu0, rd = f$mu1 - f$mu0, lrr = log(f$mu1 / f$mu0),
           n_y = sum(!is.na(d[[k]])),
           se_rd_mest = se$mest_full[["se_rd"]], se_lrr_mest = se$mest_full[["se_lrr"]],
           se_rd_naive_full = se$naive_full[["se_rd"]], se_lrr_naive_full = se$naive_full[["se_lrr"]],
           se_rd_mest_an = se$mest_an[["se_rd"]], se_rd_naive_an = se$naive_an[["se_rd"]],
           se_lrr_naive_an = se$naive_an[["se_lrr"]],
           se_mu1_mest = se$mest_full[["se_mu1"]], se_mu0_mest = se$mest_full[["se_mu0"]],
           se_mu0_naive_full = se$naive_full[["se_mu0"]])
  })
  if (validate_a) {
    w_att <- d$wgn_fin * if_else(d$tto == 1, 1, e / (1 - e))
    va <- map_dfr(outcomes, function(k) { r <- naive_svyglm(d, w_att, k); tibble(outcome = k, rd_svyglm = r[["rd"]], se_svyglm = r[["se_rd"]]) })
    out <- left_join(out, va, by = "outcome")
  }
  out %>% mutate(n = nrow(d), n_tratados = sum(d$tto == 1), n_controles = sum(d$tto == 0))
}

pool <- function(r, df_com) {
  r %>% group_by(outcome) %>% group_modify(function(x, ...) {
    m <- rubin(x$rd, x$se_rd_mest, df_com); l <- rubin(x$lrr, x$se_lrr_mest, df_com)
    nf <- rubin(x$rd, x$se_rd_naive_full, df_com); na <- rubin(x$rd, x$se_rd_naive_an, df_com)
    nal <- rubin(x$lrr, x$se_lrr_naive_an, df_com)
    tibble(n = mean(x$n), n_tratados = mean(x$n_tratados), n_controles = mean(x$n_controles), n_y = mean(x$n_y),
           mu0 = mean(x$mu0), mu1 = mean(x$mu1), rd = m[["est"]],
           se_naive = na[["se"]], se_naive_fullframe = nf[["se"]], se_mest = m[["se"]],
           ratio_se_mest_naive = m[["se"]] / na[["se"]],
           df = m[["df"]], fmi = m[["fmi"]],
           rd_lo = m[["est"]] - qt(.975, m[["df"]]) * m[["se"]], rd_hi = m[["est"]] + qt(.975, m[["df"]]) * m[["se"]],
           p = 2 * pt(-abs(m[["est"]] / m[["se"]]), m[["df"]]),
           rd_lo_naive = na[["est"]] - qt(.975, na[["df"]]) * na[["se"]], rd_hi_naive = na[["est"]] + qt(.975, na[["df"]]) * na[["se"]],
           rr = exp(l[["est"]]), rr_lo = exp(l[["est"]] - qt(.975, l[["df"]]) * l[["se"]]),
           rr_hi = exp(l[["est"]] + qt(.975, l[["df"]]) * l[["se"]]),
           rr_lo_naive = exp(nal[["est"]] - qt(.975, nal[["df"]]) * nal[["se"]]),
           rr_hi_naive = exp(nal[["est"]] + qt(.975, nal[["df"]]) * nal[["se"]]),
           fmi_lrr = l[["fmi"]])
  }) %>% ungroup()
}

fct_missing_level <- function(f) { if (!anyNA(f)) return(f); f <- addNA(f); levels(f)[is.na(levels(f))] <- "Faltante"; f }

# ---- 5. por periodo ---------------------------------------------------------------------
results <- list(); per_imp <- list(); val_a <- list()
for (per in c("2016-2019", "2020-2022")) {
  d <- dat %>% filter(period == per) %>% droplevels()
  fr <- frame %>% filter(period == per)
  des_full <- svydesign(ids = ~suppsu, strata = ~supstrata, weights = ~wt, data = fr)
  df_com <- degf(des_full)
  key_fr <- paste(fr$year, fr$caseid)
  idx_of <- function(dd) { i <- match(paste(dd$year, dd$caseid), key_fr); stopifnot(!anyNA(i)); i }
  # imputed datasets
  if (any(d$reduced)) {
    imp <- readRDS(file.path(DATA_DIR, paste0("mice_m1_", per, ".rds")))
    stopifnot(nrow(complete(imp, 1)) == nrow(d))
    sets <- map(seq_len(M_USE), function(i) {
      ci <- complete(imp, i)
      stopifnot(all(ci$etnia[!is.na(d$etnia)] == d$etnia[!is.na(d$etnia)]),
                all(ci$tto == d$tto), all(abs(ci$edad - d$edad) == 0))
      dd <- d; dd$etnia <- ci$etnia; dd$ocup <- ci$ocup; dd })
  } else sets <- list(d)
  specs <- list(
    list(name = "M1 (M-est, IM m=5)", sets = sets, fml = PS_F, y = ALL_Y),
    list(name = "Sens. C2a: riqueza v191 reescalado", sets = sets, fml = PS_FZ, y = MAIN_Y),
    list(name = "Sens. C2c: riqueza quintil v190", sets = sets, fml = PS_FQ, y = MAIN_Y),
    list(name = "Sens. a: excluye cuestionario reducido", sets = list(d %>% filter(!reduced) %>% droplevels()), fml = PS_F, y = MAIN_Y),
    list(name = "Sens. b: indicador de faltante", sets = list(d %>% mutate(etnia = fct_missing_level(etnia), ocup = fct_missing_level(ocup))), fml = PS_F, y = MAIN_Y))
  for (s in specs) {
    message(per, " | ", s$name)
    r <- imap_dfr(s$sets, function(dd, i) run_one(dd, s$fml, s$y, des_full, idx_of(dd),
                                                  validate_a = startsWith(s$name, "M1")) %>% mutate(imp = i))
    if (startsWith(s$name, "M1")) { per_imp[[per]] <- r %>% mutate(period = per); val_a[[per]] <- r %>% mutate(period = per) }
    results[[paste(per, s$name)]] <- pool(r, df_com) %>% mutate(analysis = s$name, period = per, df_com = df_com, m = length(s$sets))
  }
}
res <- bind_rows(results) %>%
  mutate(construct = case_when(str_detect(outcome, "_c7$|_c8$") ~ "C7/C8",
                               str_detect(outcome, "_alt$") ~ "C4b: consultorio privado no institucional",
                               TRUE ~ "Mantenido"),
         outcome = str_remove(outcome, "^y_") %>% str_remove("_c7$|_c8$|_alt$")) %>%
  select(analysis, period, construct, outcome, everything())
write_csv(res, file.path(RES_DIR, "m1_mest.csv"))
write_csv(bind_rows(per_imp), file.path(RES_DIR, "m1_mest_per_imputation.csv"))

# ---- 6. validación (a): H = 0 + diseño analítico == svyglm naive ---------------------------
va <- bind_rows(val_a) %>% mutate(d_rd = abs(rd - rd_svyglm), d_se = abs(se_rd_naive_an - se_svyglm),
                                  rel_se = d_se / se_svyglm)
val_a_sum <- va %>% summarise(max_abs_diff_rd = max(d_rd), max_abs_diff_se = max(d_se), max_rel_diff_se = max(rel_se))
# vs 05_m1_naive.R (2016-2019: sin imputación, misma corrida)
n05 <- read_csv(file.path(RES_DIR, "m1_naive.csv"), show_col_types = FALSE) %>%
  filter(analysis == "M1 (IM)", period == "2016-2019") %>%
  mutate(outcome = paste0("y_", outcome, case_when(str_detect(construct, "^C7") & outcome %in% c("anc1", "anc4", "anc6") ~ "_c7",
                                                    str_detect(construct, "^C7") ~ "_c8", str_detect(construct, "^m15") ~ "_alt", TRUE ~ ""))) %>%
  select(outcome, rd05 = rd, se05 = rd_se)
v05 <- va %>% filter(period == "2016-2019") %>% left_join(n05, by = "outcome") %>%
  summarise(max_abs_diff_rd_vs05 = max(abs(rd - rd05)), max_abs_diff_se_vs05 = max(abs(se_rd_naive_an - se05)))
if (val_a_sum$max_rel_diff_se > 1e-6) stop("Validación (a) FALLA: H = 0 no reproduce los EE naive (máx dif rel = ",
                                           signif(val_a_sum$max_rel_diff_se, 3), ")")

# ---- 7. validación (b): glm_weightit con cluster = PSU (2016-2019) ---------------------------
suppressPackageStartupMessages(library(WeightIt))
d16 <- dat %>% filter(period == "2016-2019") %>% droplevels()
W <- weightit(PS_F, data = d16, method = "glm", estimand = "ATT", s.weights = "wgn_fin")
X16 <- model.matrix(PS_F, data = d16); b16 <- fit_ps(X16, d16$tto, d16$wgn_fin)
ps_diff <- max(abs(expit(X16 %*% b16) - W$ps))
des_ns <- svydesign(ids = ~suppsu, weights = ~wgn_fin, data = d16)        # PSU, sin estratos
fr16 <- frame %>% filter(period == "2016-2019")
des_f16 <- svydesign(ids = ~suppsu, strata = ~supstrata, weights = ~wt, data = fr16)
idx16 <- match(paste(d16$year, d16$caseid), paste(fr16$year, fr16$caseid))
val_b <- map_dfr(c("y_parto", "y_fac", "y_facsk"), function(k) {
  dd <- d16; dd$yy <- dd[[k]]
  g <- glm_weightit(yy ~ tto, data = dd, family = quasibinomial, weightit = W, cluster = ~suppsu)
  b <- coef(g); V <- vcov(g)
  e0 <- b[[1]]; e1 <- b[[1]] + b[[2]]; dv <- function(e) plogis(e) * (1 - plogis(e))
  gr <- c(dv(e1) - dv(e0), dv(e1))
  f <- ipw_if(X16, d16$tto, d16$wgn_fin, b16, dd[[k]])
  se_ns <- contrasts_from(f$mu1, f$mu0, design_vcov(f$IF, des_ns, seq_len(nrow(d16))))[["se_rd"]]
  se_st <- contrasts_from(f$mu1, f$mu0, design_vcov(f$IF, des_f16, idx16))[["se_rd"]]
  se_nv <- contrasts_from(f$mu1, f$mu0, design_vcov(f$IF_naive, des_ns, seq_len(nrow(d16))))[["se_rd"]]
  tibble(outcome = k, rd_glm_weightit = plogis(e1) - plogis(e0), rd_mest = f$mu1 - f$mu0,
         se_glm_weightit = sqrt(drop(t(gr) %*% V %*% gr)), se_mest_psu_sin_estratos = se_ns,
         se_naive_psu_sin_estratos = se_nv, se_mest_psu_con_estratos_marco = se_st,
         ratio_gw_vs_mest_sin_estratos = sqrt(drop(t(gr) %*% V %*% gr)) / se_ns)
}) %>% mutate(max_abs_ps_diff_weightit = ps_diff)

# ---- 8. validación (c): jacobianos analíticos vs diferencias finitas (2016-2019, parto) -----
y <- d16$y_parto; f <- ipw_if(X16, d16$tto, d16$wgn_fin, b16, y)
g_mu0 <- function(bb) { o <- exp(as.vector(X16 %*% bb)); sum(d16$wgn_fin * (1 - d16$tto) * o * (y - f$mu0)) }
g_beta <- function(bb) { e <- expit(as.vector(X16 %*% bb)); colSums(X16 * (d16$wgn_fin * (d16$tto - e))) }
h <- 1e-6
H_num <- sapply(seq_along(b16), function(j) { bp <- b16; bm <- b16; bp[j] <- bp[j] + h; bm[j] <- bm[j] - h; (g_mu0(bp) - g_mu0(bm)) / (2 * h) })
J_beta <- sapply(seq_along(b16), function(j) { bp <- b16; bm <- b16; bp[j] <- bp[j] + h; bm[j] <- bm[j] - h; (g_beta(bp) - g_beta(bm)) / (2 * h) })
e16 <- expit(as.vector(X16 %*% b16)); A16 <- crossprod(X16 * (d16$wgn_fin * e16 * (1 - e16)), X16)
val_c <- tibble(check = c("H analítico vs d sum psi_mu0 / d beta numérico (máx dif rel)",
                          "-A analítico vs d sum psi_beta / d beta numérico (máx dif rel)"),
                value = c(max(abs(H_num - f$H)) / max(abs(f$H)), max(abs(J_beta + A16)) / max(abs(A16))))

val <- bind_rows(
  tibble(check = c("(a) máx |dif RD| H=0 vs svyglm", "(a) máx |dif EE RD| H=0 vs svyglm", "(a) máx dif relativa EE",
                   "(a) máx |dif RD| vs 05_m1_naive (2016-2019)", "(a) máx |dif EE| vs 05_m1_naive (2016-2019)"),
         value = c(val_a_sum$max_abs_diff_rd, val_a_sum$max_abs_diff_se, val_a_sum$max_rel_diff_se,
                   v05$max_abs_diff_rd_vs05, v05$max_abs_diff_se_vs05)),
  val_c)
write_csv(val, file.path(RES_DIR, "validation_mest_m1.csv"))
write_csv(val_b, file.path(RES_DIR, "validation_mest_m1_glm_weightit.csv"))
writeLines(c(paste("seed =", SEED), paste("M_USE =", M_USE), capture.output(sessionInfo())),
           file.path(RES_DIR, "sessioninfo_mest.txt"))
print(val); print(val_b)
message("Hecho M-est")
