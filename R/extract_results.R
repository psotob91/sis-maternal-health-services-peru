# extract_results.R
# ---------------------------------------------------------------------------
# Reads the result tables that the original analysis already wrote to
# Tables/*.docx and saves them as plain CSV files in results/, so that the
# Quarto manuscript can pull the numbers programmatically.
#
# This script does NOT re-run or modify the analysis. It only transcribes the
# cells of existing output tables, verbatim (as text). When the analysis is
# re-run and Tables/*.docx change, re-run this script and re-render the paper.
#
# Usage (from the repository root):
#   Rscript R/extract_results.R
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(officer)
})

tables <- c(
  table1_periods          = "Tables/Tabla1_periodos.docx",
  table1_pooled           = "Tables/Tabla1.docx",
  effects_2016_2019       = "Tables/Tabla_Efectos_2016_2019.docx",
  effects_2020_2022       = "Tables/Tabla_Efectos_2020_2022.docx",
  effects_pooled          = "Tables/Tabla_Efectos.docx",
  effects_sensitivity_dr  = "Tables/Tabla_Efectos_Sensitivity_Doble_Robusto.docx",
  crude_outcomes_periods  = "Tables/Tabla_outcomes_crudos_periodos.docx",
  crude_outcomes_pooled   = "Tables/Tabla_outcomes_crudos.docx",
  edited_tables           = "Tables/Tablas_Editadas.docx"
)

dir.create("results", showWarnings = FALSE)
# results/ is fully regenerated on each run
unlink(list.files("results", pattern = "\\.csv$", full.names = TRUE))

# A document may hold more than one table (table_index identifies each one;
# requires officer >= 0.7).
docx_tables_to_dfs <- function(path) {
  s <- officer::docx_summary(officer::read_docx(path))
  cells <- s[s$content_type == "table cell", c("table_index", "row_id", "cell_id", "text")]
  lapply(split(cells, cells$table_index), function(cl) {
    m <- matrix(NA_character_, nrow = max(cl$row_id), ncol = max(cl$cell_id))
    for (i in seq_len(nrow(cl))) m[cl$row_id[i], cl$cell_id[i]] <- trimws(cl$text[i])
    df <- as.data.frame(m[-1, , drop = FALSE], stringsAsFactors = FALSE)
    hdr <- m[1, ]
    empty <- is.na(hdr) | hdr == ""
    hdr[empty] <- paste0("V", which(empty))
    names(df) <- make.unique(hdr)
    df
  })
}

for (nm in names(tables)) {
  dfs <- docx_tables_to_dfs(tables[[nm]])
  for (k in seq_along(dfs)) {
    suffix <- if (length(dfs) > 1) paste0("_t", k) else ""
    out <- file.path("results", paste0(nm, suffix, ".csv"))
    utils::write.csv(dfs[[k]], out, row.names = FALSE, na = "", fileEncoding = "UTF-8")
    message("wrote ", out, " (", nrow(dfs[[k]]), " rows x ", ncol(dfs[[k]]), " cols)")
  }
}
