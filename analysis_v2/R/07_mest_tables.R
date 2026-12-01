# analysis_v2 — paso 7: tablas del informe para la M-estimation (sección 9).
# Entradas: results_v2/m1_mest.csv, m1_naive.csv, scenarios.csv (S0 = 2024), validaciones.
# Salidas: results_v2/m1_mest_conclusions.csv, results_v2/m1_mest_report_tables.md

source(here::here("analysis_v2", "R", "00_setup.R"))
LAB <- c(anc1 = "APN >=1", anc4 = "APN >=4", anc6 = "APN >=6", anc_num = "N.º visitas APN",
         parto = "Parto calificado", fac = "Parto en establecimiento", facsk = "Parto institucional (INEI)",
         pn2 = "Postnatal RN <=2 d", pn7 = "Postnatal RN <=7 d", pn30 = "Postnatal RN <=30 d")
ORD <- names(LAB)
k <- function(o) if_else(o == "anc_num", 1, 100)
ci <- function(o, e, l, h) sprintf("%.2f (%.2f; %.2f)", k(o) * e, k(o) * l, k(o) * h)
cir <- function(e, l, h) sprintf("%.3f (%.3f; %.3f)", e, l, h)
md <- function(df) c(paste0("| ", paste(names(df), collapse = " | "), " |"),
                     paste0("|", paste(rep("---", ncol(df)), collapse = "|"), "|"),
                     apply(df, 1, function(r) paste0("| ", paste(r, collapse = " | "), " |")))
ordr <- function(df) df %>% mutate(outcome = factor(outcome, ORD)) %>% arrange(period, outcome) %>% mutate(outcome = as.character(outcome))

me <- read_csv(file.path(RES_DIR, "m1_mest.csv"), show_col_types = FALSE)
m1 <- me %>% filter(startsWith(analysis, "M1"), construct == "Mantenido") %>% ordr()
nv <- read_csv(file.path(RES_DIR, "m1_naive.csv"), show_col_types = FALSE) %>%
  filter(analysis == "M1 (IM)", str_detect(construct, "^Mantenido")) %>%
  select(period, outcome, rd_n = rd, rd_lo_n = rd_lo, rd_hi_n = rd_hi)
s0 <- read_csv(file.path(RES_DIR, "scenarios.csv"), show_col_types = FALSE) %>% filter(scenario == "S0") %>%
  select(period, outcome, rd0 = rd, rd0_lo = rd_lo, rd0_hi = rd_hi, rr0 = rr, rr0_lo = rr_lo, rr0_hi = rr_hi)

# T1 principal
t1 <- m1 %>% transmute(Periodo = period, Desenlace = LAB[outcome],
  `μ0 / μ1` = if_else(outcome == "anc_num", sprintf("%.2f / %.2f", mu0, mu1), sprintf("%.1f / %.1f", 100 * mu0, 100 * mu1)),
  `RD (IC 95%) M-est` = ci(outcome, rd, rd_lo, rd_hi), `RR (IC 95%) M-est` = cir(rr, rr_lo, rr_hi),
  p = if_else(p < 0.001, "<0.001", sprintf("%.3f", p)),
  `EE naive` = sprintf("%.3f", k(outcome) * se_naive), `EE M-est` = sprintf("%.3f", k(outcome) * se_mest),
  `Razón EE` = sprintf("%.2f", ratio_se_mest_naive), FMI = sprintf("%.3f", fmi))

# T2 conclusiones
cc <- m1 %>% left_join(s0, by = c("period", "outcome")) %>% left_join(nv, by = c("period", "outcome")) %>%
  mutate(sig0 = rd0_lo > 0 | rd0_hi < 0, sign = rd_lo_n > 0 | rd_hi_n < 0, sigm = rd_lo > 0 | rd_hi < 0,
         d0 = k(outcome) * (rd - rd0), dn = k(outcome) * (rd - rd_n),
         thr = if_else(outcome == "anc_num", 0.1, 1),
         vs2024 = case_when(sign(rd) != sign(rd0) ~ "Sí: cambia el signo",
                            sigm != sig0 ~ if_else(sigm, "Sí: IC ahora excluye 0", "Sí: IC ahora incluye 0"),
                            abs(d0) > thr ~ "Solo magnitud", TRUE ~ "No"),
         vsnaive = case_when(sign(rd) != sign(rd_n) ~ "Sí: cambia el signo",
                             sigm != sign ~ if_else(sigm, "Sí: IC ahora excluye 0", "Sí: IC ahora incluye 0"),
                             abs(dn) > thr ~ "Solo magnitud", TRUE ~ "No"))
write_csv(cc, file.path(RES_DIR, "m1_mest_conclusions.csv"))
t2 <- cc %>% transmute(Periodo = period, Desenlace = LAB[outcome],
  `2024 (S0) RD` = ci(outcome, rd0, rd0_lo, rd0_hi), `M1 naive RD` = ci(outcome, rd_n, rd_lo_n, rd_hi_n),
  `M1 M-est RD` = ci(outcome, rd, rd_lo, rd_hi), `RR 2024` = cir(rr0, rr0_lo, rr0_hi), `RR M-est` = cir(rr, rr_lo, rr_hi),
  `IC excluye 0 (2024 / naive / M-est)` = paste(if_else(sig0, "sí", "no"), if_else(sign, "sí", "no"), if_else(sigm, "sí", "no"), sep = " / "),
  `Δ vs 2024` = sprintf("%+.2f", d0), `¿Cambia vs 2024?` = vs2024, `¿Cambia vs M1 naive?` = vsnaive)

# T3 sensibilidades (RD M-est)
sens <- me %>% filter(construct == "Mantenido" | startsWith(analysis, "M1")) %>%
  mutate(col = case_when(startsWith(analysis, "M1") & construct == "Mantenido" ~ "M1",
                         startsWith(analysis, "M1") & construct == "C7/C8" ~ "C7/C8",
                         startsWith(analysis, "M1") ~ "C4b", TRUE ~ str_remove(analysis, ":.*$"))) %>%
  mutate(txt = ci(outcome, rd, rd_lo, rd_hi)) %>% select(period, outcome, col, txt) %>%
  pivot_wider(names_from = col, values_from = txt) %>% ordr() %>%
  transmute(Periodo = period, Desenlace = LAB[outcome], M1, `Sens. a (excluye reducido)` = `Sens. a`,
            `Sens. b (indicador)` = `Sens. b`, `C4b (consultorio no inst.)` = C4b,
            `C7/C8 (APN calificada / postnatal materno)` = `C7/C8`, `C2a (v191 reesc.)` = `Sens. C2a`, `C2c (v190)` = `Sens. C2c`)
sens[is.na(sens)] <- "—"

va <- read_csv(file.path(RES_DIR, "validation_mest_m1.csv"), show_col_types = FALSE) %>% mutate(value = signif(value, 3))
vb <- read_csv(file.path(RES_DIR, "validation_mest_m1_glm_weightit.csv"), show_col_types = FALSE) %>%
  transmute(Desenlace = LAB[str_remove(outcome, "^y_")], `RD glm_weightit` = sprintf("%.5f", rd_glm_weightit),
            `RD propio` = sprintf("%.5f", rd_mest), `EE glm_weightit (PSU)` = sprintf("%.6f", se_glm_weightit),
            `EE M-est propio (PSU, sin estratos)` = sprintf("%.6f", se_mest_psu_sin_estratos),
            `Razón` = sprintf("%.7f", ratio_gw_vs_mest_sin_estratos),
            `EE M-est (PSU + estratos, marco completo)` = sprintf("%.6f", se_mest_psu_con_estratos_marco),
            `EE naive (PSU, sin estratos)` = sprintf("%.6f", se_naive_psu_sin_estratos))
dec <- m1 %>% group_by(period) %>% summarise(`H07 (marco completo / analítico), naive` = sprintf("%.4f – %.4f", min(se_naive_fullframe / se_naive), max(se_naive_fullframe / se_naive)),
                                             `M-est / naive` = sprintf("%.3f – %.3f", min(ratio_se_mest_naive), max(ratio_se_mest_naive)))

out <- c("## T1 M1 M-estimation", "", md(t1), "", "## T2 Conclusiones", "", md(t2), "",
         "## T3 Sensibilidades M-est", "", md(sens), "", "## T4 Validación (a) y (c)", "", md(va), "",
         "## T5 Validación (b)", "", md(vb), "", "## T6 Descomposición de EE", "", md(dec), "")
writeLines(out, file.path(RES_DIR, "m1_mest_report_tables.md"), useBytes = TRUE)
message("Hecho tablas")
