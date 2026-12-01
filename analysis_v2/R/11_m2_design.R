# analysis_v2 — paso 11: ETAPA DE DISEÑO de M2 (C-10), ciega al desenlace.
# M2 = M1 + región natural ENDES (SHREGION) en el PS, ambos periodos. Aquí SOLO se mira balance
# (ningún desenlace entra en el PS ni en los diagnósticos; los desenlaces solo entran como
# predictores del modelo de imputación, como en M1).
# Criterio preespecificado: |SMD| ponderado < 0.1 en todas las covariables del PS, la región natural
# y el panel de referencia (quintil v190, rango de riqueza dentro de 2018-2019), en todas las
# imputaciones. Si falla, se refina en este orden y se documenta cada iteración:
#   it0: PS M1 + región natural
#   it1: it0 + región natural x área
#   it2: it1 + departamento x área
# Salidas: results_v2/m2_design_balance.csv (todas las iteraciones), m2_design_summary.csv,
#          shregion_coverage.csv; analysis_v2/data/mice_m2_2020-2022.rds (m = 5, con región natural).

source(here::here("analysis_v2", "R", "00_setup.R"))
source(here("analysis_v2", "R", "mest_functions.R"))
source(here("analysis_v2", "R", "m1_data.R"))
suppressPackageStartupMessages({ library(rms); library(mice) })
M_USE <- 5
set.seed(SEED)

shreg <- read_shregion()
write_csv(shreg %>% count(year, shregion_code, shregion_lab), file.path(RES_DIR, "shregion_coverage.csv"))
dat <- add_macro(build_m1(load_lb(), 12), shreg)
stopifnot(!anyNA(dat$macro))

# imputación con la región natural en el modelo (congenialidad con el PS de M2)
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

wm <- function(x, w) sum(w * x) / sum(w)
smd_tab <- function(X, t, w) apply(X, 2, function(x) {
  m1 <- wm(x[t == 1], w[t == 1]); m0 <- wm(x[t == 0], w[t == 0])
  s1 <- sqrt(wm((x[t == 1] - m1)^2, w[t == 1])); if (is.na(s1) || s1 == 0) NA_real_ else (m1 - m0) / s1 })
bal_X <- function(d) {
  fs <- c("region", "area", "macro", "educ", "ocup", "etnia", "marital", "yearf", "ch_tipo_nac", "parity3", "ch_sex")
  dd <- d %>% mutate(wq = factor(wealth_q))
  X <- model.matrix(~ edad + wealth_rank + region + area + macro + educ + ocup + etnia + marital + yearf +
                      ch_tipo_nac + parity3 + ch_sex + wq, data = dd,
                    contrasts.arg = lapply(dd[, c(fs, "wq")], contrasts, contrasts = FALSE))[, -1]
  colnames(X) <- str_replace(colnames(X), "^wq", "v190 quintile ")
  X
}

CANDIDATES <- list(
  it0 = PS_F_M2,
  it1 = update(PS_F_M2, . ~ . + macro:area),
  it2 = update(PS_F_M2, . ~ . + macro:area + region:area))

all_bal <- list(); summ <- list()
for (per in c("2016-2019", "2020-2022")) {
  d <- dat %>% filter(period == per) %>% droplevels()
  sets <- if (any(d$reduced)) {
    f <- file.path(DATA_DIR, paste0("mice_m2_", per, ".rds"))
    imp <- if (file.exists(f)) readRDS(f) else { i <- impute_m2(d, M_USE, SEED); saveRDS(i, f); i }
    map(seq_len(M_USE), function(i) { ci <- complete(imp, i); stopifnot(all(ci$tto == d$tto))
      dd <- d; dd$etnia <- ci$etnia; dd$ocup <- ci$ocup; dd })
  } else list(d)
  for (it in names(CANDIDATES)) {
    b <- imap_dfr(sets, function(dd, i) {
      X <- model.matrix(CANDIDATES[[it]], data = dd); q <- qr(X); X <- X[, sort(q$pivot[seq_len(q$rank)]), drop = FALSE]
      e <- as.vector(expit(X %*% fit_ps(X, dd$tto, dd$wgn_fin)))
      att <- if_else(dd$tto == 1, 1, e / (1 - e)); w <- dd$wgn_fin * att; wc <- w[dd$tto == 0]
      B <- bal_X(dd)
      s <- smd_tab(B, dd$tto, w); s0 <- smd_tab(B, dd$tto, dd$wgn_fin)
      r <- tibble(covariate = names(s), smd_before = s0, smd_after = s)
      in1819 <- dd$year %in% 2018:2019
      if (any(in1819)) r <- bind_rows(r, tibble(covariate = "Wealth rank within 2018-2019",
        smd_before = smd_tab(matrix(dd$wealth_rank[in1819]), dd$tto[in1819], dd$wgn_fin[in1819]),
        smd_after = smd_tab(matrix(dd$wealth_rank[in1819]), dd$tto[in1819], w[in1819])))
      r %>% mutate(imp = i, ess_controls = sum(wc)^2 / sum(wc^2), max_att = max(att[dd$tto == 0]), n_par = ncol(X))
    })
    bb <- b %>% group_by(covariate) %>% summarise(smd_before = mean(smd_before), smd_after_mean = mean(smd_after),
                                                  smd_after_maxabs = max(abs(smd_after)), .groups = "drop") %>%
      mutate(period = per, iteration = it)
    all_bal[[paste(per, it)]] <- bb
    summ[[paste(per, it)]] <- tibble(period = per, iteration = it, formula_extra = c(it0 = "+ macro", it1 = "+ macro + macro:area", it2 = "+ macro + macro:area + region:area")[[it]],
                                     n_par = mean(b$n_par), max_abs_smd_after = max(bb$smd_after_maxabs, na.rm = TRUE),
                                     worst_covariate = bb$covariate[which.max(bb$smd_after_maxabs)],
                                     n_over_0.1 = sum(bb$smd_after_maxabs >= 0.1, na.rm = TRUE),
                                     ess_controls = mean(b$ess_controls), max_att = max(b$max_att),
                                     passes = max(bb$smd_after_maxabs, na.rm = TRUE) < 0.1)
    message(per, " ", it, ": max |SMD| = ", round(max(bb$smd_after_maxabs, na.rm = TRUE), 3))
  }
}
write_csv(bind_rows(all_bal), file.path(RES_DIR, "m2_design_balance.csv"))
s <- bind_rows(summ)
# PS final: la primera iteración que pasa en AMBOS periodos (misma fórmula en los dos, por consistencia)
pass_both <- s %>% group_by(iteration) %>% summarise(ok = all(passes)) %>% filter(ok) %>% pull(iteration)
final_it <- if (length(pass_both)) pass_both[1] else NA_character_
s$final <- s$iteration == final_it
write_csv(s, file.path(RES_DIR, "m2_design_summary.csv"))
print(as.data.frame(s)); message("PS final de M2: ", final_it)
