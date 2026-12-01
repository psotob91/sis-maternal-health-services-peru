# analysis_v2 — diagnóstico: tabula por año código numérico y etiqueta de cada variable usada
# en v1 (desenlaces, exposición, covariables, filtros) para detectar categorías que el mapeo
# 2024 por texto de etiqueta deja fuera, en NA o en 0. Salida: results_v2/code_tabs.csv
# (year, module, var, code, label, n) y results_v2/var_labels.csv (etiqueta de variable).

source(here::here("analysis_v2", "R", "00_setup.R"))

VARS <- list(
  REC0111  = c("v013", "v015", "v024", "v025", "v026", "v106", "v131", "v190", "v022", "v023"),
  REC41    = c("midx", "m2a", "m2b", "m2c", "m2d", "m2e", "m2f", "m2g", "m2h", "m2i", "m2j", "m2k",
               "m2l", "m2m", "m2n", "m3a", "m3b", "m3c", "m3d", "m3e", "m3f", "m3g", "m3h", "m3i",
               "m3j", "m3k", "m3l", "m3m", "m3n", "m13", "m14", "m15", "m62", "m63", "m64", "m65",
               "m66", "m67", "m68", "m70", "m71", "m72", "m73"),
  REC42    = c("v481", "v481a", "v481b", "v481c", "v481d", "v481e", "v481f", "v481g", "v481h",
               "v481x"),
  RE516171 = c("v502", "v731", "v705", "v701"),
  REC21    = c("b0", "b4", "b5", "b8", "bord")
)

tab_one <- function(y, mod, vars) {
  f <- list.files(file.path(RAW_DIR, y), pattern = paste0("^", mod, "\\.sav$"),
                  ignore.case = TRUE, full.names = TRUE)
  d <- read_endes(y, mod, vars)
  vl <- map_chr(vars, function(v) {
    a <- attr(d[[v]], "label")
    if (is.null(a)) NA_character_ else paste(as.character(a), collapse = " | ")
  })
  labs_tbl <- tibble(year = y, module = mod, var = vars, var_label = vl,
                     present = vars %in% tolower(names(read_sav(f, n_max = 0))))
  counts <- map_dfr(vars, function(v) {
    x <- d[[v]]
    if (all(is.na(x))) return(tibble(var = v, code = NA_character_, label = NA_character_, n = nrow(d)))
    tibble(code = as.character(num(x)), label = lab(x)) %>%
      count(code, label) %>% mutate(var = v, .before = 1)
  }) %>% mutate(year = y, module = mod, .before = 1)
  list(counts = counts, labs = labs_tbl)
}

out <- map(YEARS, function(y) imap(VARS, function(v, m) tab_one(y, m, v)))
code_tabs  <- map_dfr(out, ~ map_dfr(.x, "counts"))
var_labels <- map_dfr(out, ~ map_dfr(.x, "labs"))

# v191 (puntaje de riqueza): resumen por año para ver la escala
v191 <- map_dfr(YEARS, function(y) {
  d <- read_endes(y, "REC0111", c("v191", "v190"))
  x <- num(d$v191)
  tibble(year = y, n = length(x), min = min(x, na.rm = TRUE), p25 = quantile(x, .25, na.rm = TRUE),
         median = median(x, na.rm = TRUE), p75 = quantile(x, .75, na.rm = TRUE),
         max = max(x, na.rm = TRUE), sd = sd(x, na.rm = TRUE))
})

write_csv(code_tabs, file.path(RES_DIR, "code_tabs.csv"))
write_csv(var_labels, file.path(RES_DIR, "var_labels.csv"))
write_csv(v191, file.path(RES_DIR, "v191_scale_by_year.csv"))
message("code_tabs: ", nrow(code_tabs), " filas")
