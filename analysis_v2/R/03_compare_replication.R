# analysis_v2 — paso 3: compara (A) la réplica v1 sin modificar (replication_v1/Tables/*.docx)
# y (B) el escenario S0 reconstruido desde crudos (results_v2/scenarios.csv) con los
# resultados publicados (results/effects_*.csv, table1_periods.csv).
# Salidas: results_v2/replication_effects_compare.csv, results_v2/replication_table1_compare.csv

source(here::here("analysis_v2", "R", "00_setup.R"))
suppressPackageStartupMessages(library(officer))

OUT_ORDER <- c("anc1", "anc4", "anc6", "anc_num", "parto", "fac", "facsk", "pn2", "pn7", "pn30")

# parse a 4-column effects table (seguro_tto, PO, RR, RD) in the v1 layout
parse_effects <- function(tab, src, period) {
  names(tab) <- c("grp", "PO", "RR", "RD")
  tab <- tab %>% filter(grp != "seguro_tto")
  hdr <- which(is.na(tab$PO) | tab$PO == "")
  tab$outcome <- OUT_ORDER[cumsum(seq_len(nrow(tab)) %in% hdr)]
  tab <- tab[-hdr, ]
  first_num <- function(s) as.numeric(str_extract(s, "-?[0-9.]+"))
  ci <- function(s, k) as.numeric(str_match(s, "\\((-?[0-9.]+)%? a (-?[0-9.]+)%?\\)")[, k + 1])
  c0 <- tab %>% filter(str_detect(grp, "Ning")) %>% transmute(outcome, po0_txt = PO, po0 = first_num(PO))
  c1 <- tab %>% filter(str_detect(grp, "SIS")) %>%
    transmute(outcome, po1_txt = PO, rr_txt = RR, rd_txt = RD, po1 = first_num(PO), rr = first_num(RR),
              rr_lo = ci(RR, 1), rr_hi = ci(RR, 2), rd = first_num(RD), rd_lo = ci(RD, 1), rd_hi = ci(RD, 2))
  left_join(c0, c1, by = "outcome") %>% mutate(source = src, period = period, .before = 1)
}
read_docx_table <- function(f) {
  x <- docx_summary(read_docx(f)) %>% filter(content_type == "table cell")
  x %>% select(row_id, cell_id, text) %>% arrange(cell_id) %>%
    pivot_wider(names_from = cell_id, values_from = text) %>%
    arrange(row_id) %>% select(-row_id) %>% as.data.frame()
}
read_pub <- function(f) {
  x <- read_csv(f, show_col_types = FALSE, locale = locale(encoding = "UTF-8"), col_types = cols(.default = "c"))
  as.data.frame(x)
}

eff <- bind_rows(
  parse_effects(read_pub(here("results", "effects_2016_2019.csv")), "publicado", "2016-2019"),
  parse_effects(read_pub(here("results", "effects_2020_2022.csv")), "publicado", "2020-2022"),
  parse_effects(read_docx_table(here("replication_v1", "Tables", "Tabla_Efectos_2016_2019.docx")), "replica_A", "2016-2019"),
  parse_effects(read_docx_table(here("replication_v1", "Tables", "Tabla_Efectos_2020_2022.docx")), "replica_A", "2020-2022"))

s0 <- read_csv(file.path(RES_DIR, "scenarios.csv"), show_col_types = FALSE) %>%
  filter(scenario == "S0") %>%
  mutate(k = if_else(outcome == "anc_num", 1, 100),
         source = "S0_v2", po0 = po0 * k, po1 = po1 * k, rd = rd * k, rd_lo = rd_lo * k, rd_hi = rd_hi * k) %>%
  select(source, period, outcome, po0, po1, rr, rr_lo, rr_hi, rd, rd_lo, rd_hi)

pub <- eff %>% filter(source == "publicado")
cmp <- bind_rows(eff %>% filter(source == "replica_A"), s0) %>%
  select(source, period, outcome, po0, po1, rr, rr_lo, rr_hi, rd, rd_lo, rd_hi) %>%
  left_join(pub %>% select(period, outcome, pub_po0 = po0, pub_po1 = po1, pub_rr = rr, pub_rr_lo = rr_lo,
                           pub_rr_hi = rr_hi, pub_rd = rd, pub_rd_lo = rd_lo, pub_rd_hi = rd_hi),
            by = c("period", "outcome")) %>%
  mutate(d_po0 = po0 - pub_po0, d_po1 = po1 - pub_po1, d_rr = rr - pub_rr, d_rd = rd - pub_rd,
         d_rd_lo = rd_lo - pub_rd_lo, d_rd_hi = rd_hi - pub_rd_hi)
# text identity of replica A vs published (exact string match of every cell)
txt <- eff %>% select(source, period, outcome, po0_txt, po1_txt, rr_txt, rd_txt) %>%
  pivot_longer(ends_with("_txt")) %>% pivot_wider(names_from = source, values_from = value) %>%
  mutate(identical = publicado == replica_A)
write_csv(cmp, file.path(RES_DIR, "replication_effects_compare.csv"))
write_csv(txt, file.path(RES_DIR, "replication_effects_text_identity.csv"))
message("Celdas idénticas réplica A vs publicado: ", sum(txt$identical, na.rm = TRUE), " / ", nrow(txt))
message("Máx |dif| S0 vs publicado (RD, pp): ",
        round(max(abs(cmp$d_rd[cmp$source == "S0_v2"]), na.rm = TRUE), 3))

# ---- Tabla 1: réplica A (docx) vs publicado (csv) ----------------------------------------
f_t1 <- here("replication_v1", "Tables", "Tabla1_periodos.docx")
if (file.exists(f_t1)) {
  a <- read_docx_table(f_t1); p <- read_pub(here("results", "table1_periods.csv"))
  # docx: label | total (2 cols) | 2016-2019 (2) | 2020-2022 (2); published csv: label | 2016-2019 | 2020-2022
  a <- a[, c(1, 4, 5, 6, 7)]
  names(a) <- names(p)
  a <- a %>% filter(!is.na(V1)); p <- p %>% filter(!is.na(V1))
  key <- function(z) z %>% mutate(V1 = str_squish(V1)) %>% group_by(V1) %>% mutate(dup = row_number()) %>% ungroup()
  t1 <- full_join(key(p) %>% pivot_longer(-c(V1, dup), values_to = "publicado"),
                  key(a) %>% pivot_longer(-c(V1, dup), values_to = "replica_A"), by = c("V1", "dup", "name")) %>%
    mutate(identical = str_squish(publicado) == str_squish(replica_A))
  write_csv(t1, file.path(RES_DIR, "replication_table1_compare.csv"))
  message("Tabla 1 celdas idénticas: ", sum(t1$identical, na.rm = TRUE), " / ", sum(!is.na(t1$publicado)))
}
