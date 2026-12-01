# analysis_v2 — paso 13: salidas para el manuscrito de M2 (análisis principal, C-10) en results_v2/manuscript/
# (versión de 09_manuscript_outputs.R para M2: región natural en el PS, Tabla 1 y love plot).
# Original de 09:
#   table1_m2.csv, tableS1_outcomes_m2.csv, effects_m1_mest.csv, flow_m2.csv, numbers_m2.csv,
#   figS_ps_<periodo>.png, figS_love_<periodo>.png, figS_ecdf_age_<periodo>.png,
#   figS_ecdf_wealth_<periodo>.png (300 dpi; primera imputación en 2020-2022).
# Requiere: 06_mest.R (m1_mest.csv), 08_sens_f207.R (sens_f207.csv), 05_m1_naive.R (mice, flow_v2).

source(here::here("analysis_v2", "R", "00_setup.R"))
source(here("analysis_v2", "R", "mest_functions.R"))
source(here("analysis_v2", "R", "m1_data.R"))
suppressPackageStartupMessages({ library(rms); library(mice); library(ggplot2) })
OUT <- file.path(RES_DIR, "manuscript"); dir.create(OUT, showWarnings = FALSE)
PERIODS <- c("2016-2019", "2020-2022")
COL <- c("SIS only" = "#2a78d6", "Uninsured" = "#eb6834")   # validated categorical slots 1-2

lb <- load_lb()
dat <- add_macro(build_m1(lb, 12), read_shregion())
CANDIDATES <- list(it0 = PS_F_M2, it1 = update(PS_F_M2, . ~ . + macro:area),
                   it2 = update(PS_F_M2, . ~ . + macro:area + region:area))
dsum <- read_csv(file.path(RES_DIR, "m2_design_summary.csv"), show_col_types = FALSE)
PS_F <- CANDIDATES[[unique(dsum$iteration[dsum$final])]]   # PS final de M2
grp <- function(t) factor(if_else(t == 1, "SIS only", "Uninsured"), levels = c("SIS only", "Uninsured"))

# ---- English labels ------------------------------------------------------------------------
en <- function(d) d %>% mutate(
  group = grp(tto),
  age_group = cut(edad, c(14, 19, 24, 29, 34, 39, 44, 49), labels = c("15-19", "20-24", "25-29", "30-34", "35-39", "40-44", "45-49")),
  area_en = recode(as.character(area), Rural = "Rural", Urbano = "Urban"),
  educ_en = factor(recode(as.character(educ), "No educación" = "No education", Primaria = "Primary",
                          Secundaria = "Secondary", Superior = "Higher"), levels = c("No education", "Primary", "Secondary", "Higher")),
  work_en = factor(case_when(is.na(ocup) ~ "Not asked (reduced questionnaire)", ocup == "Trabaja" ~ "Working",
                             TRUE ~ "Not working"), levels = c("Working", "Not working", "Not asked (reduced questionnaire)")),
  tongue_en = factor(case_when(is.na(etnia) ~ "Not asked (reduced questionnaire)", etnia == "Castellano" ~ "Spanish",
                               etnia == "Quechua" ~ "Quechua", TRUE ~ "Aymara or other native language"),
                     levels = c("Spanish", "Quechua", "Aymara or other native language", "Not asked (reduced questionnaire)")),
  wq_en = factor(as.character(wealth_q), levels = as.character(1:5),
                 labels = c("Q1 (poorest)", "Q2", "Q3", "Q4", "Q5 (richest)")),
  wrank100 = 100 * wealth_rank,
  marital_en = factor(recode(as.character(marital), Actual = "Currently in union",
                             Anterior = "Formerly in union", Nunca = "Never in union"),
                      levels = c("Currently in union", "Formerly in union", "Never in union")),
  parity_en = factor(as.character(parity3), levels = c("1", "2-3", "4+")),
  sex_en = recode(as.character(ch_sex), Mujer = "Female", Varon = "Male"),
  mult_en = recode(as.character(ch_tipo_nac), Unico = "Singleton", Multiple = "Multiple"),
  dead_en = if_else(child_dead %in% 1, "Deceased", "Alive"),
  year_en = as.character(year),
  macro_en = factor(recode(as.character(macro), "Lima Metropolitana" = "Metropolitan Lima", "Resto Costa" = "Rest of coast",
                           Sierra = "Highlands", Selva = "Amazon (selva)"),
                    levels = c("Metropolitan Lima", "Rest of coast", "Highlands", "Amazon (selva)")))

wmean <- function(x, w) sum(w * x) / sum(w)
wsd <- function(x, w) sqrt(sum(w * (x - wmean(x, w))^2) / sum(w))

# ---- Table 1 ---------------------------------------------------------------------------------
T1_CAT <- c("Age group (years)" = "age_group", "Region" = "region", "Natural region (ENDES)" = "macro_en", "Area of residence" = "area_en",
            "Education" = "educ_en", "Employment (last 12 months)" = "work_en", "Mother tongue" = "tongue_en",
            "Wealth quintile (INEI, survey-specific)" = "wq_en", "Marital status" = "marital_en",
            "Parity (birth order)" = "parity_en", "Survey year" = "year_en", "Child sex" = "sex_en",
            "Type of birth" = "mult_en", "Child vital status at interview" = "dead_en")
T1_NUM <- c("Maternal age (years)" = "edad", "Wealth index, within-year weighted percentile" = "wrank100",
            "Child age (months)" = "age_m")
d1 <- en(dat)
t1 <- map_dfr(PERIODS, function(per) {
  dp <- d1 %>% filter(period == per)
  map_dfr(levels(dp$group), function(g) {
    x <- dp %>% filter(group == g)
    head <- tibble(variable = "N", level = "", n = nrow(x),
                   stat = 100 * sum(x$wgn_fin) / sum(dp$wgn_fin), kind = "n")
    cats <- imap_dfr(T1_CAT, function(v, lbl) {
      lev <- if (is.factor(d1[[v]])) levels(droplevels(d1[[v]])) else sort(unique(d1[[v]]))
      map_dfr(lev, function(l) tibble(variable = lbl, level = l, n = sum(x[[v]] == l, na.rm = TRUE),
                                      stat = 100 * sum(x$wgn_fin[x[[v]] %in% l]) / sum(x$wgn_fin), kind = "cat"))
    })
    nums <- imap_dfr(T1_NUM, function(v, lbl) tibble(variable = lbl, level = "mean (SD)", n = sum(!is.na(x[[v]])),
                                                       stat = wmean(x[[v]], x$wgn_fin), sd = wsd(x[[v]], x$wgn_fin), kind = "num"))
    bind_rows(head, cats, nums) %>% mutate(period = per, group = g)
  })
}) %>% mutate(display = case_when(kind == "n" ~ sprintf("%s (%.1f%%)", format(n, big.mark = ",", trim = TRUE), stat),
                                  kind == "cat" ~ sprintf("%s (%.1f)", format(n, big.mark = ",", trim = TRUE), stat),
                                  TRUE ~ sprintf("%.1f (%.1f)", stat, sd)))
t1w <- t1 %>% mutate(col = paste(period, group, sep = " | ")) %>% select(variable, level, col, display) %>%
  pivot_wider(names_from = col, values_from = display, values_fill = "—")
write_csv(t1w, file.path(OUT, "table1_m2.csv"))
write_csv(t1 %>% select(period, group, variable, level, n_unweighted = n, weighted_pct_or_mean = stat, weighted_sd = sd),
          file.path(OUT, "table1_m2_long.csv"))

# ---- Table S1: outcomes ----------------------------------------------------------------------
OUT_EN <- c(y_anc1 = "ANC: >=1 visit (any provider)", y_anc4 = "ANC: >=4 visits (any provider)",
            y_anc6 = "ANC: >=6 visits (any provider)", y_anc_num = "ANC: number of visits",
            y_parto = "Delivery attended by skilled personnel", y_fac = "Delivery in a health facility",
            y_facsk = "Institutional delivery (facility + skilled personnel; INEI definition)",
            y_pn2 = "Newborn postnatal check by skilled personnel <=2 days",
            y_pn7 = "Newborn postnatal check by skilled personnel <=7 days",
            y_pn30 = "Newborn postnatal check by skilled personnel <=30 days",
            y_anc1_c7 = "Variant: >=1 ANC visit and >=1 with skilled personnel",
            y_anc4_c7 = "Variant: >=4 ANC visits and >=1 with skilled personnel",
            y_anc6_c7 = "Variant: >=6 ANC visits and >=1 with skilled personnel",
            y_pn2_c8 = "Variant: maternal postnatal check by skilled personnel <=2 days",
            y_pn7_c8 = "Variant: maternal postnatal check by skilled personnel <=7 days",
            y_pn30_c8 = "Variant: maternal postnatal check by skilled personnel <=30 days")
s1 <- map_dfr(PERIODS, function(per) map_dfr(c("SIS only", "Uninsured"), function(g) {
  x <- d1 %>% filter(period == per, group == g)
  imap_dfr(OUT_EN, function(lbl, v) {
    y <- x[[v]]; ok <- !is.na(y)
    if (v == "y_anc_num") tibble(outcome = lbl, n_observed = sum(ok), n_missing = sum(!ok), n_yes = NA_integer_,
                                 unweighted = sprintf("%.2f (%.2f)", mean(y[ok]), sd(y[ok])),
                                 weighted = sprintf("%.2f (%.2f)", wmean(y[ok], x$wgn_fin[ok]), wsd(y[ok], x$wgn_fin[ok])))
    else tibble(outcome = lbl, n_observed = sum(ok), n_missing = sum(!ok), n_yes = sum(y[ok] == 1),
                unweighted = sprintf("%.1f", 100 * mean(y[ok])), weighted = sprintf("%.1f", 100 * wmean(y[ok], x$wgn_fin[ok])))
  }) %>% mutate(period = per, group = g, .before = 1)
}))
write_csv(s1 %>% rename(`unweighted % or mean (SD)` = unweighted, `weighted % or mean (SD)` = weighted),
          file.path(OUT, "tableS1_outcomes_m2.csv"))

# ---- Effects table (M2) ---------------------------------------------------------------------
me <- read_csv(file.path(RES_DIR, "m2_mest.csv"), show_col_types = FALSE)
m1 <- read_csv(file.path(RES_DIR, "m1_mest.csv"), show_col_types = FALSE)
k <- function(o) if_else(o == "anc_num", 1, 100)
fci <- function(o, e, l, h) if_else(is.na(e), "", sprintf("%.2f (%.2f to %.2f)", k(o) * e, k(o) * l, k(o) * h))
main <- me %>% filter(analysis == "M2 (principal)", construct == "Mantenido")
col_of <- function(df, nm) df %>% transmute(period, outcome, !!nm := fci(outcome, rd, rd_lo, rd_hi))
sens_cols <- c("Sens. a: excluye cuestionario reducido" = "RD sens. (a) reduced questionnaire excluded",
               "Sens. b: indicador de faltante" = "RD sens. (b) missing-indicator",
               "Sens. AIPW completo" = "RD AIPW (full outcome model)",
               "Sens. AIPW parsimonioso" = "RD AIPW parsimonious outcome model",
               "Sens. AIPW completo + Firth" = "RD AIPW full outcome model + Firth",
               "Sens. AIPW parsimonioso + Firth" = "RD AIPW parsimonious + Firth",
               "Sens. Entropy balancing" = "RD entropy balancing",
               "Sens. hijos <= 24 meses" = "RD children <=24 months",
               "Sens. C2a: riqueza v191 reescalado" = "RD wealth: rescaled v191 score",
               "Sens. C2c: riqueza quintil v190" = "RD wealth: INEI quintile v190")
eff <- main %>% transmute(period, outcome, outcome_label = OUT_EN[paste0("y_", outcome)],
  n, n_sis = n_tratados, n_uninsured = n_controles,
  mu0 = if_else(outcome == "anc_num", round(mu0, 2), round(100 * mu0, 1)),
  mu1 = if_else(outcome == "anc_num", round(mu1, 2), round(100 * mu1, 1)),
  rd = round(k(outcome) * rd, 2), rd_lo = round(k(outcome) * rd_lo, 2), rd_hi = round(k(outcome) * rd_hi, 2),
  `RD (95% CI)` = sprintf("%.2f (%.2f to %.2f)", rd, rd_lo, rd_hi),
  rr = round(rr, 3), rr_lo = round(rr_lo, 3), rr_hi = round(rr_hi, 3),
  `RR (95% CI)` = sprintf("%.3f (%.3f to %.3f)", rr, rr_lo, rr_hi), p = signif(p, 3), fmi = round(fmi, 4),
  `E-value (point)` = round(evalue_point, 2), `E-value (CI limit)` = round(evalue_ci, 2))
for (a in names(sens_cols)) eff <- eff %>% left_join(col_of(me %>% filter(analysis == a, construct == "Mantenido"), sens_cols[[a]]), by = c("period", "outcome"))
eff <- eff %>%
  left_join(col_of(me %>% filter(analysis == "M2 (principal)", str_detect(construct, "^C4b")), "RD private doctor's office not a facility (C4b)"), by = c("period", "outcome")) %>%
  left_join(col_of(me %>% filter(analysis == "M2 (principal)", construct == "C7/C8"), "RD alternative construct (skilled ANC / maternal postnatal)"), by = c("period", "outcome")) %>%
  left_join(col_of(m1 %>% filter(startsWith(analysis, "M1"), construct == "Mantenido"), "RD M1 (pre-specified PS, without natural region)"), by = c("period", "outcome")) %>%
  mutate(outcome = factor(outcome, c("anc1", "anc4", "anc6", "anc_num", "parto", "fac", "facsk", "pn2", "pn7", "pn30"))) %>%
  arrange(period, outcome) %>% mutate(across(where(is.character), ~ replace_na(.x, "")))
write_csv(eff, file.path(OUT, "effects_m2_mest.csv"))

# ---- Flow ------------------------------------------------------------------------------------
STEP_EN <- c("Live births in the 5 years before the interview (REC41)", "Most recent birth (midx = 1)",
             "Completed women's interview", "Mother aged 15-49 years",
             "Mother tongue not foreign (missing retained and imputed)", "Child aged <=12 months (alive or deceased)",
             "SIS only or uninsured", "Complete covariates (except mother tongue and employment, imputed)")
fl <- read_csv(file.path(RES_DIR, "flow_v2.csv"), show_col_types = FALSE, col_types = cols(year = "c")) %>%
  filter(version == "M1", year == "Total") %>%
  transmute(period, step_no, step = STEP_EN[step_no], group = "All", n, n_excluded)
fin <- d1 %>% group_by(period, group) %>%
  summarise(n = n(), reduced = sum(reduced), deceased = sum(child_dead %in% 1), .groups = "drop") %>%
  pivot_longer(c(n, reduced, deceased), names_to = "what", values_to = "n") %>%
  mutate(step_no = 9 + match(what, c("n", "reduced", "deceased")) / 10,
         step = recode(what, n = "Analytic sample", reduced = "  of whom reduced (telephone) questionnaire, mother tongue/employment imputed",
                       deceased = "  of whom most recent child deceased at interview"),
         group = as.character(group), n_excluded = NA_real_) %>% select(-what)
write_csv(bind_rows(fl, fin) %>% arrange(period, step_no, group), file.path(OUT, "flow_m2.csv"))

# ---- PS, weights, balance (5 imputations) and figures (imputation 1) --------------------------
smd_tab <- function(X, t, w) apply(X, 2, function(x) {
  m1 <- wmean(x[t == 1], w[t == 1]); m0 <- wmean(x[t == 0], w[t == 0]); s1 <- wsd(x[t == 1], w[t == 1])
  if (is.na(s1) || s1 == 0) NA_real_ else (m1 - m0) / s1 })
BAL_NAMES <- function(X) {
  nm <- colnames(X)
  nm %>% str_replace("^regionr?", "Region: ") %>% str_replace("^area", "Area: ") %>% str_replace("^macro", "Natural region: ") %>% str_replace("Lima Metropolitana", "Metropolitan Lima") %>% str_replace("Resto Costa", "Rest of coast") %>% str_replace("Sierra", "Highlands") %>% str_replace("Selva", "Amazon (selva)") %>% str_replace("^educ", "Education: ") %>%
    str_replace("^ocup", "Employment: ") %>% str_replace("^etnia", "Mother tongue: ") %>% str_replace("^marital", "Marital: ") %>%
    str_replace("^yearf", "Year: ") %>% str_replace("^ch_tipo_nac", "Type of birth: ") %>% str_replace("^parity3", "Parity: ") %>%
    str_replace("^ch_sex", "Child sex: ") %>%
    str_replace("No trabaja", "Not working") %>% str_replace("No educación", "No education") %>%
    str_replace("Actual$", "Currently in union") %>% str_replace("Mujer", "Female") %>%
    str_replace("Urbano", "Urban") %>% str_replace("Trabaja", "Working") %>% str_replace("Castellano", "Spanish") %>%
    str_replace("Aymara/otras nativas", "Aymara/other native") %>% str_replace("Varon", "Male") %>% str_replace("Unico", "Singleton") %>%
    str_replace("Primaria", "Primary") %>% str_replace("Secundaria", "Secondary") %>% str_replace("Superior", "Higher") %>%
    str_replace("Anterior", "Formerly in union") %>% str_replace("Nunca", "Never in union")
}
bal_matrix <- function(d) {
  X <- model.matrix(~ edad + wealth_rank + region + macro + area + educ + ocup + etnia + marital + yearf + ch_tipo_nac + parity3 + ch_sex,
                    data = d, contrasts.arg = lapply(d[, c("region", "macro", "area", "educ", "ocup", "etnia", "marital", "yearf", "ch_tipo_nac", "parity3", "ch_sex")],
                                                     contrasts, contrasts = FALSE))[, -1]
  colnames(X) <- BAL_NAMES(X); colnames(X)[colnames(X) == "edad"] <- "Maternal age"
  colnames(X)[colnames(X) == "wealth_rank"] <- "Wealth (within-year percentile)"; X
}
theme_m <- theme_minimal(base_size = 10) + theme(panel.grid.minor = element_blank(), legend.position = "top",
                                                 legend.title = element_blank(), plot.caption = element_text(hjust = 0, size = 7.5))
nums <- list(); smd_all <- list()
for (per in PERIODS) {
  d <- dat %>% filter(period == per) %>% droplevels()
  sets <- if (any(d$reduced)) {
    imp <- readRDS(file.path(DATA_DIR, paste0("mice_m2_", per, ".rds")))
    map(1:5, function(i) { ci <- complete(imp, i); dd <- d; dd$etnia <- ci$etnia; dd$ocup <- ci$ocup; dd })
  } else list(d)
  diag <- imap_dfr(sets, function(dd, i) {
    X <- model.matrix(PS_F, data = dd); q <- qr(X); X <- X[, sort(q$pivot[seq_len(q$rank)]), drop = FALSE]
    e <- as.vector(expit(X %*% fit_ps(X, dd$tto, dd$wgn_fin)))
    att <- if_else(dd$tto == 1, 1, e / (1 - e)); w <- dd$wgn_fin * att; wc <- w[dd$tto == 0]
    B <- bal_matrix(dd)
    s_before <- smd_tab(B, dd$tto, dd$wgn_fin); s_after <- smd_tab(B, dd$tto, w)
    if (i == 1) {
      smd_all[[per]] <<- tibble(covariate = names(s_before), before = s_before, after = s_after)
      tag <- paste0(str_replace(per, "-", "_"), "_m2")
      cap <- NULL  # BMC: figure legends go in the manuscript, not inside the image
      cap_note <- paste("Main analysis (M2): propensity score includes ENDES natural region.", if (length(sets) > 1) "2020-2022: first of 5 multiple imputations of mother tongue and employment (reduced questionnaire)." else "2016-2019: no missing covariates.")
      # PS distribution
      pd <- bind_rows(tibble(ps = e, group = grp(dd$tto), w = dd$wgn_fin, panel = "Before weighting (survey weights)"),
                      tibble(ps = e, group = grp(dd$tto), w = w, panel = "After ATT weighting")) %>%
        group_by(panel, group) %>% mutate(w = w / sum(w)) %>% ungroup() %>%
        mutate(panel = factor(panel, c("Before weighting (survey weights)", "After ATT weighting")))
      p <- ggplot(pd, aes(ps, weight = w, colour = group, fill = group)) +
        geom_density(alpha = 0.15, linewidth = 0.6, adjust = 0.8) + facet_wrap(~panel) +
        scale_colour_manual(values = COL) + scale_fill_manual(values = COL) +
        labs(x = "Propensity score (probability of SIS-only affiliation)", y = "Weighted density",
             title = paste0("Propensity score distribution, ", per), caption = cap) + theme_m
      ggsave(file.path(OUT, paste0("figS_ps_", tag, ".png")), p, width = 7, height = 3.6, dpi = 300, bg = "white")
      # love plot
      lp <- smd_all[[per]] %>% mutate(covariate = reorder(covariate, abs(before))) %>%
        pivot_longer(c(before, after), names_to = "sample", values_to = "smd") %>%
        mutate(sample = factor(recode(sample, before = "Before weighting", after = "After ATT weighting"),
                               c("Before weighting", "After ATT weighting")))
      p <- ggplot(lp, aes(abs(smd), covariate, colour = sample, shape = sample)) +
        geom_vline(xintercept = 0.1, linetype = 2, colour = "grey40") + geom_point(size = 2) +
        scale_colour_manual(values = c("Before weighting" = "#eb6834", "After ATT weighting" = "#2a78d6")) +
        scale_shape_manual(values = c(16, 17)) +
        labs(x = "Absolute standardized mean difference (dashed line: 0.1)", y = NULL,
             title = paste0("Covariate balance, ", per), caption = cap) + theme_m + theme(axis.text.y = element_text(size = 6.5))
      ggsave(file.path(OUT, paste0("figS_love_", tag, ".png")), p, width = 6.5, height = 9, dpi = 300, bg = "white")
      # weighted ECDFs
      ecdf_plot <- function(x, xlab, file) {
        ed <- bind_rows(tibble(x = x, group = grp(dd$tto), w = dd$wgn_fin, panel = "Before weighting (survey weights)"),
                        tibble(x = x, group = grp(dd$tto), w = w, panel = "After ATT weighting")) %>%
          group_by(panel, group) %>% arrange(x, .by_group = TRUE) %>% mutate(F = cumsum(w) / sum(w)) %>% ungroup() %>%
          mutate(panel = factor(panel, c("Before weighting (survey weights)", "After ATT weighting")))
        p <- ggplot(ed, aes(x, F, colour = group)) + geom_step(linewidth = 0.6) + facet_wrap(~panel) +
          scale_colour_manual(values = COL) + labs(x = xlab, y = "Weighted cumulative proportion",
                                                   title = paste0(xlab, ": weighted ECDF, ", per), caption = cap) + theme_m
        ggsave(file.path(OUT, file), p, width = 7, height = 3.6, dpi = 300, bg = "white")
      }
      ecdf_plot(dd$edad, "Maternal age (years)", paste0("figS_ecdf_age_", tag, ".png"))
      ecdf_plot(100 * dd$wealth_rank, "Wealth index (within-year weighted percentile)", paste0("figS_ecdf_wealth_", tag, ".png"))
    }
    tibble(imp = i, ps_min = min(e), ps_max = max(e), att_max = max(att[dd$tto == 0]),
           w_rel_max = max(wc) / mean(wc), ess = sum(wc)^2 / sum(wc^2), smd_max_after = max(abs(s_after), na.rm = TRUE),
           smd_max_before = max(abs(s_before), na.rm = TRUE))
  })
  mm <- me %>% filter(analysis == "M2 (principal)", construct == "Mantenido", period == per)
  nums[[per]] <- tibble(
    period = per, n = nrow(d), n_sis = sum(d$tto == 1), n_uninsured = sum(d$tto == 0),
    n_reduced_questionnaire = sum(d$reduced), n_child_deceased = sum(d$child_dead %in% 1),
    pct_sis_weighted = round(100 * sum(d$wgn_fin[d$tto == 1]) / sum(d$wgn_fin), 1),
    ps_min = round(min(diag$ps_min), 3), ps_max = round(max(diag$ps_max), 3),
    max_att_weight_odds = round(max(diag$att_max), 1), max_control_weight_relative_to_mean = round(max(diag$w_rel_max), 1),
    ess_controls_mean = round(mean(diag$ess)), smd_max_before = round(max(diag$smd_max_before), 3),
    smd_max_after = round(max(diag$smd_max_after), 3), fmi_max = round(max(mm$fmi), 4),
    se_ratio_mest_naive_min = round(min(mm$ratio_se_mest_naive), 3), se_ratio_mest_naive_max = round(max(mm$ratio_se_mest_naive), 3),
    n_imputations = length(sets))
}
numbers <- bind_rows(nums) %>% pivot_longer(-period, names_to = "quantity", values_to = "value",
                                            values_transform = as.character)
write_csv(numbers, file.path(OUT, "numbers_m2.csv"))
write_csv(bind_rows(smd_all, .id = "period"), file.path(OUT, "balance_smd_m2_imp1.csv"))
message("Hecho salidas del manuscrito")
