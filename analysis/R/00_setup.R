# Configuración común: paquetes, rutas, semilla y funciones auxiliares.
# Proyecto: efecto ATT de la afiliación solo-SIS frente a ningún seguro sobre el uso de
# servicios materno-perinatales (ENDES 2016-2019 y 2020-2022).
#
# Se ejecuta desde cualquier carpeta del repositorio; las rutas se resuelven con here()
# (raíz = carpeta del repositorio, marcada por el .Rproj y .git).
#
# Supuestos de lectura (verificados en 02_build_data.R con tabulaciones por año):
#   - Los nombres de variable están en MAYÚSCULA en unas rondas y en minúscula en otras, y
#     la extensión es .SAV o .sav: ambas cosas se normalizan aquí.
#   - Se lee siempre el CÓDIGO numérico (haven); la etiqueta solo se usa donde
#     el código cambia de significado entre rondas.
#   - Datos crudos de SOLO LECTURA. Ubicación configurable (orden de prioridad):
#       1. variables de entorno ENDES_RAW y ENDES_RAW_FORMAT;
#       2. analysis/paths.local.yaml (no versionado; plantilla: analysis/paths.example.yaml);
#       3. por defecto Data/Raw (junction de solo lectura), formato "sav_dirs".
#     Formatos: "sav_dirs"  = <raw>/<año>/<MÓDULO>.sav (archivos ya extraídos; formato usado en el análisis);
#               "zip_vault" = <raw>/<año>/portal/*.zip (ZIP del portal INEI): se extrae a
#                             un temporal solo el .sav pedido.
#     RE516171 (estado civil y trabajo) está en el módulo 71 (2016-2019) / 1635 (2020-2022) del portal.

suppressPackageStartupMessages({
  library(here)
  library(haven)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(purrr)
  library(stringr)
})

options(dplyr.summarise.inform = FALSE, survey.lonely.psu = "adjust")

`%||%` <- function(a, b) if (is.null(a)) b else a
.paths_cfg <- function() {
  f <- here("analysis", "paths.local.yaml")
  cfg <- if (file.exists(f)) yaml::read_yaml(f) else list()
  list(raw_dir = Sys.getenv("ENDES_RAW", unset = cfg$raw_dir %||% here("Data", "Raw")),
       raw_format = Sys.getenv("ENDES_RAW_FORMAT", unset = cfg$raw_format %||% "sav_dirs"),
       b25_txt = Sys.getenv("ENDES_B25_TXT", unset = cfg$b25_txt %||% ""))   # opcional, solo script 16
}
.cfg <- .paths_cfg()
RAW_DIR    <- .cfg$raw_dir
RAW_FORMAT <- match.arg(.cfg$raw_format, c("sav_dirs", "zip_vault"))
DATA_DIR <- here("analysis", "data")      # archivos individuales derivados (fuera de git)
RES_DIR  <- here("results")               # resultados agregados (CSV)
for (d in c(DATA_DIR, file.path(RES_DIR, "manuscript"))) dir.create(d, showWarnings = FALSE, recursive = TRUE)

YEARS <- 2016:2022
SEED  <- 20261130
set.seed(SEED)

# Ruta del .sav de un módulo y año, según el formato configurado.
endes_file <- function(year, module) {
  pat <- paste0("(^|/)", module, "[.]sav$")
  if (RAW_FORMAT == "sav_dirs") {
    f <- list.files(file.path(RAW_DIR, year), pattern = paste0("^", module, "[.]sav$"),
                    ignore.case = TRUE, full.names = TRUE)
    if (length(f) != 1) stop("Módulo ", module, " no encontrado (o duplicado) en ", year)
    return(f)
  }
  zips <- list.files(file.path(RAW_DIR, year, "portal"), pattern = "[.]zip$", full.names = TRUE)
  for (z in zips) {
    ent <- utils::unzip(z, list = TRUE)$Name
    hit <- ent[grepl(pat, ent, ignore.case = TRUE)]
    if (length(hit) >= 1) {
      out <- file.path(tempdir(), "endes", year)
      dir.create(out, recursive = TRUE, showWarnings = FALSE)
      utils::unzip(z, files = hit[1], exdir = out, junkpaths = TRUE)
      return(file.path(out, basename(hit[1])))
    }
  }
  stop("Módulo ", module, " no encontrado en los ZIP de ", file.path(RAW_DIR, year, "portal"))
}

# Lee variables seleccionadas de un módulo ENDES para un año (insensible a mayúsculas).
read_endes <- function(year, module, vars) {
  f <- endes_file(year, module)
  nm  <- names(read_sav(f, n_max = 0))
  sel <- nm[tolower(nm) %in% tolower(vars)]
  d <- read_sav(f, col_select = all_of(sel))
  names(d) <- tolower(names(d))
  for (v in setdiff(tolower(vars), names(d))) d[[v]] <- NA   # variable ausente en esa ronda
  d$year <- year
  d
}

lab <- function(x) as.character(as_factor(x, levels = "labels"))
num <- function(x) as.numeric(zap_labels(x))

# Quita tildes y normaliza espacios.
strip_acc <- function(x) {
  x %>% str_trim() %>%
    str_replace_all("[áàäâÁÀÄÂ]", "a") %>% str_replace_all("[éèëêÉÈËÊ]", "e") %>%
    str_replace_all("[íìïîÍÌÏÎ]", "i") %>% str_replace_all("[óòöôÓÒÖÔ]", "o") %>%
    str_replace_all("[úùüûÚÙÜÛ]", "u") %>% str_replace_all("[ñÑ]", "n") %>%
    str_replace_all(" +", " ") %>% str_to_title()
}
