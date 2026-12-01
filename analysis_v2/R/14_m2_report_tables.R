# analysis_v2 — paso 14: tablas markdown de la sección 12 (M2). Salida: results_v2/m2_report_tables.md
source(here::here("analysis_v2", "R", "00_setup.R"))
LAB <- c(anc1 = "APN ≥1", anc4 = "APN ≥4", anc6 = "APN ≥6", anc_num = "N.º visitas", parto = "Parto calificado",
         fac = "Parto en establecimiento", facsk = "Parto institucional (INEI)", pn2 = "Postnatal RN ≤2 d",
         pn7 = "Postnatal RN ≤7 d", pn30 = "Postnatal RN ≤30 d")
k <- function(o) if_else(o == "anc_num", 1, 100)
f <- function(o, e, l, h) if_else(is.na(e), "—", sprintf("%.2f (%.2f; %.2f)", k(o) * e, k(o) * l, k(o) * h))
md <- function(df) c(paste0("| ", paste(names(df), collapse = " | "), " |"), paste0("|", paste(rep("---", ncol(df)), collapse = "|"), "|"),
                     apply(df, 1, function(r) paste0("| ", paste(r, collapse = " | "), " |")))
ordr <- function(d) d %>% mutate(o = match(outcome, names(LAB))) %>% arrange(period, o) %>% select(-o)
r <- read_csv(file.path(RES_DIR, "m2_mest.csv"), show_col_types = FALSE)
m1 <- read_csv(file.path(RES_DIR, "m1_mest.csv"), show_col_types = FALSE) %>% filter(startsWith(analysis, "M1"), construct == "Mantenido")
s0 <- read_csv(file.path(RES_DIR, "scenarios.csv"), show_col_types = FALSE) %>% filter(scenario == "S0")
rules <- read_csv(file.path(RES_DIR, "m2_rules.csv"), show_col_types = FALSE)
m2 <- r %>% filter(analysis == "M2 (principal)", construct == "Mantenido")
t1 <- m2 %>% left_join(m1 %>% select(period, outcome, rd1 = rd, lo1 = rd_lo, hi1 = rd_hi), by = c("period", "outcome")) %>%
  left_join(s0 %>% select(period, outcome, rd0 = rd, lo0 = rd_lo, hi0 = rd_hi), by = c("period", "outcome")) %>% ordr() %>%
  transmute(Periodo = period, Desenlace = LAB[outcome], `μ0 / μ1` = if_else(outcome == "anc_num", sprintf("%.2f / %.2f", mu0, mu1), sprintf("%.1f / %.1f", 100 * mu0, 100 * mu1)),
            `RD M2 (principal)` = f(outcome, rd, rd_lo, rd_hi), `RR M2` = sprintf("%.3f (%.3f; %.3f)", rr, rr_lo, rr_hi),
            p = if_else(p < 0.001, "<0.001", sprintf("%.3f", p)), `RD M1 (PS preespecificado)` = f(outcome, rd1, lo1, hi1),
            `RD 2024 (S0)` = f(outcome, rd0, lo0, hi0), `Razón EE M-est/naive` = sprintf("%.2f", ratio_se_mest_naive),
            FMI = sprintf("%.4f", fmi), `E-value (punto / IC)` = sprintf("%.2f / %.2f", evalue_point, evalue_ci))
est <- c("M2 (principal)" = "IPW M2", "Sens. AIPW completo" = "AIPW completo", "Sens. AIPW completo + Firth" = "AIPW completo + Firth",
         "Sens. AIPW parsimonioso" = "AIPW parsimonioso", "Sens. AIPW parsimonioso + Firth" = "AIPW parsim. + Firth",
         "Sens. Entropy balancing" = "Entropy balancing")
t2 <- r %>% filter(analysis %in% names(est), construct == "Mantenido") %>% mutate(col = est[analysis], txt = f(outcome, rd, rd_lo, rd_hi)) %>%
  select(period, outcome, col, txt) %>% pivot_wider(names_from = col, values_from = txt) %>% left_join(rules %>% select(period, outcome, rule, max_abs_dev_se), by = c("period", "outcome")) %>%
  ordr() %>% transmute(Periodo = period, Desenlace = LAB[outcome], !!!syms(unname(est)), `Máx desviación (EE)` = sprintf("%.2f", max_abs_dev_se), Regla = rule)
sens <- c("Sens. a: excluye cuestionario reducido" = "(a) excluye reducido", "Sens. b: indicador de faltante" = "(b) indicador",
          "Sens. hijos <= 24 meses" = "≤24 meses", "Sens. C2a: riqueza v191 reescalado" = "C2a v191 reesc.", "Sens. C2c: riqueza quintil v190" = "C2c v190")
t3 <- bind_rows(r %>% filter(analysis %in% names(sens), construct == "Mantenido") %>% mutate(col = sens[analysis]),
                r %>% filter(analysis == "M2 (principal)", construct != "Mantenido") %>% mutate(col = if_else(construct == "C7/C8", "C7/C8", "C4b"))) %>%
  mutate(txt = f(outcome, rd, rd_lo, rd_hi)) %>% select(period, outcome, col, txt) %>% pivot_wider(names_from = col, values_from = txt) %>%
  ordr() %>% transmute(Periodo = period, Desenlace = LAB[outcome], !!!syms(unname(sens)), C4b = coalesce(C4b, "—"), `C7/C8` = coalesce(`C7/C8`, "—"))
pg <- read_csv(file.path(RES_DIR, "m2_prognostic_smd.csv"), show_col_types = FALSE)
pg1 <- read_csv(file.path(RES_DIR, "sens_c09_diagnostics.csv"), show_col_types = FALSE) %>% select(period, outcome, prognostic_model, smd_m1_ipw = smd_ipw_weights, smd_m1_ebal = smd_ebal_weights)
t4 <- pg %>% left_join(pg1, by = c("period", "outcome", "prognostic_model")) %>% filter(outcome %in% c("parto", "fac", "facsk", "anc1", "pn7")) %>% ordr() %>%
  transmute(Periodo = period, Desenlace = LAB[outcome], `Modelo pronóstico` = prognostic_model, EPV = sprintf("%.1f", epv),
            `SMD pron. IPW M1` = sprintf("%.3f", smd_m1_ipw), `SMD pron. IPW M2` = sprintf("%.3f", smd_ipw_weights),
            `SMD pron. ebal M1` = sprintf("%.3f", smd_m1_ebal), `SMD pron. ebal M2` = sprintf("%.3f", smd_ebal_weights))
writeLines(c("## T1", "", md(t1), "", "## T2", "", md(t2), "", "## T3", "", md(t3), "", "## T4", "", md(t4), ""),
           file.path(RES_DIR, "m2_report_tables.md"), useBytes = TRUE)
message("Hecho tablas M2")
