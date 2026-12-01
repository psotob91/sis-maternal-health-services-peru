# analysis_v2 — paso 4: tablas en markdown para el informe
# (manuscript/docs/analisis_v2_escenarios.md). Salida: results_v2/report_tables.md

source(here::here("analysis_v2", "R", "00_setup.R"))

res  <- read_csv(file.path(RES_DIR, "scenarios.csv"), show_col_types = FALSE)
diag <- read_csv(file.path(RES_DIR, "scenarios_diagnostics.csv"), show_col_types = FALSE)
OUT_ORDER <- c("anc1", "anc4", "anc6", "anc_num", "parto", "fac", "facsk", "pn2", "pn7", "pn30")
SC_ORDER <- c("S0", "C1_etnia", "C2a_v191res", "C2b_rank", "C2c_v190", "C3_paridad", "C4_m15",
              "C4b_m15_32", "C5_fallec", "C6_estrato", "C7_apn_cal", "C8_pn_madre", "S_all",
              "S_all_v191res", "S_all_v190", "S_all_C7C8", "S_all_C9")

md_table <- function(df) {
  h <- paste0("| ", paste(names(df), collapse = " | "), " |")
  s <- paste0("|", paste(rep("---", ncol(df)), collapse = "|"), "|")
  b <- apply(df, 1, function(r) paste0("| ", paste(r, collapse = " | "), " |"))
  paste(c(h, s, b), collapse = "\n")
}
fmt_rd <- function(outcome, x) if_else(outcome == "anc_num", sprintf("%.2f", x), sprintf("%.2f", 100 * x))

r <- res %>% mutate(rd_txt = fmt_rd(outcome, rd),
                    ci_txt = paste0(rd_txt, " (", fmt_rd(outcome, rd_lo), "; ", fmt_rd(outcome, rd_hi), ")"))

lines <- c("# Tablas generadas por analysis_v2/R/04_report_tables.R", "")

# 1. RD por escenario (columnas) x desenlace (filas), por periodo; pp (visitas para anc_num)
for (per in c("2016-2019", "2020-2022")) {
  w <- r %>% filter(period == per) %>% select(outcome, scenario, rd_txt) %>%
    pivot_wider(names_from = scenario, values_from = rd_txt) %>%
    mutate(outcome = factor(outcome, OUT_ORDER)) %>% arrange(outcome) %>%
    select(outcome, any_of(SC_ORDER))
  lines <- c(lines, paste0("## RD (pp; visitas para anc_num), periodo ", per), "", md_table(w), "")
}
# 2. Cambio respecto de S0 (RD escenario - RD S0), pp
for (per in c("2016-2019", "2020-2022")) {
  s0 <- r %>% filter(period == per, scenario == "S0") %>% select(outcome, rd0 = rd)
  w <- r %>% filter(period == per, scenario != "S0") %>% left_join(s0, by = "outcome") %>%
    mutate(delta = fmt_rd(outcome, rd - rd0)) %>% select(outcome, scenario, delta) %>%
    pivot_wider(names_from = scenario, values_from = delta) %>%
    mutate(outcome = factor(outcome, OUT_ORDER)) %>% arrange(outcome) %>% select(outcome, any_of(SC_ORDER))
  lines <- c(lines, paste0("## Cambio del RD respecto de S0 (pp), periodo ", per), "", md_table(w), "")
}
# 3. Compacta S0 vs S_all con IC
cmp <- r %>% filter(scenario %in% c("S0", "S_all", "S_all_C7C8")) %>%
  select(period, outcome, scenario, ci_txt) %>% pivot_wider(names_from = scenario, values_from = ci_txt) %>%
  mutate(outcome = factor(outcome, OUT_ORDER)) %>% arrange(period, outcome)
lines <- c(lines, "## RD (IC 95%) S0 vs S_all vs S_all_C7C8", "", md_table(cmp), "")
# 4. Diagnósticos
dg <- diag %>% mutate(scenario = factor(scenario, SC_ORDER)) %>% arrange(period, scenario) %>%
  transmute(period, scenario, n, n_tratados, n_controles, n_cov_na,
            ESS_c = round(ess_controles), w_att_max = round(w_att_max, 1),
            w_ctrl_max_rel = round(w_ctrl_max_rel, 1),
            SMDmax_own = round(smd_max_own, 3), var_own = smd_max_own_var,
            SMDmax_ref = round(smd_max_ref, 3), var_ref = smd_max_ref_var,
            SMD_rank_1819 = round(smd_wealthrank_2018_19, 3), SMD_rank_all = round(smd_wealthrank_all, 3))
lines <- c(lines, "## Diagnósticos por escenario", "", md_table(dg), "")
# 5. Réplica
if (file.exists(file.path(RES_DIR, "replication_effects_compare.csv"))) {
  rc <- read_csv(file.path(RES_DIR, "replication_effects_compare.csv"), show_col_types = FALSE) %>%
    mutate(outcome = factor(outcome, OUT_ORDER)) %>% arrange(source, period, outcome) %>%
    transmute(source, period, outcome, po0 = round(po0, 2), pub_po0, po1 = round(po1, 2), pub_po1,
              rd = round(rd, 2), pub_rd, rd_ci = paste0(round(rd_lo, 2), "; ", round(rd_hi, 2)),
              pub_rd_ci = paste0(pub_rd_lo, "; ", pub_rd_hi), rr = round(rr, 2), pub_rr)
  lines <- c(lines, "## Réplica: A (código 2024 sin modificar) y S0 (v2) frente a lo publicado", "", md_table(rc), "")
}
# 6. Etnicidad en la muestra S0: etiqueta v1 vs código, por año
e <- map_dfr(c("2016-2019", "2020-2022"), function(p) readRDS(file.path(DATA_DIR, paste0("analytic_S0_", p, ".rds")))) %>%
  count(year, etnia_v1, etnia_c) %>% arrange(year, etnia_v1)
lines <- c(lines, "## Muestra S0: etnia v1 (etiqueta) vs por código, por año", "", md_table(e), "")

writeLines(lines, file.path(RES_DIR, "report_tables.md"), useBytes = TRUE)
message("report_tables.md escrito")
