# analysis_v2 — paso 15a: datos AGREGADOS para las figuras suplementarias de M2 (sin datos individuales).
# Primera imputación en 2020-2022 (2016-2019 no tiene faltantes). PS final de M2 (11_m2_design.R).
# Salidas (results_v2/manuscript/): figdata_ps_density_m2.csv (densidad ponderada del PS en una
# grilla de 256 puntos), figdata_ecdf_m2.csv (ECDF ponderada de edad y rango de riqueza en grilla).

source(here::here("analysis_v2", "R", "00_setup.R"))
source(here("analysis_v2", "R", "mest_functions.R"))
source(here("analysis_v2", "R", "m1_data.R"))
suppressPackageStartupMessages({ library(rms); library(mice) })
OUT <- file.path(RES_DIR, "manuscript")

CANDIDATES <- list(it0 = PS_F_M2, it1 = update(PS_F_M2, . ~ . + macro:area),
                   it2 = update(PS_F_M2, . ~ . + macro:area + region:area))
dsum <- read_csv(file.path(RES_DIR, "m2_design_summary.csv"), show_col_types = FALSE)
PS_M2 <- CANDIDATES[[unique(dsum$iteration[dsum$final])]]
dat <- add_macro(build_m1(load_lb(), 12), read_shregion())

dens <- list(); ecd <- list()
for (per in c("2016-2019", "2020-2022")) {
  d <- dat %>% filter(period == per) %>% droplevels()
  if (any(d$reduced)) { ci <- complete(readRDS(file.path(DATA_DIR, paste0("mice_m2_", per, ".rds"))), 1); d$etnia <- ci$etnia; d$ocup <- ci$ocup }
  X <- model.matrix(PS_M2, data = d); q <- qr(X); X <- X[, sort(q$pivot[seq_len(q$rank)]), drop = FALSE]
  e <- as.vector(expit(X %*% fit_ps(X, d$tto, d$wgn_fin)))
  w_after <- d$wgn_fin * if_else(d$tto == 1, 1, e / (1 - e))
  for (wt in c("before", "after")) {
    w <- if (wt == "before") d$wgn_fin else w_after
    for (g in c(1, 0)) {
      s <- d$tto == g; ws <- w[s] / sum(w[s])
      dd <- density(e[s], weights = ws, from = 0, to = 1, n = 256, adjust = 0.8)
      dens[[length(dens) + 1]] <- tibble(period = per, weighting = wt, group = if (g == 1) "SIS only" else "Uninsured",
                                         ps = dd$x, density = dd$y)
      for (v in c("age", "wealth")) {
        x <- if (v == "age") d$edad[s] else 100 * d$wealth_rank[s]
        grid <- if (v == "age") 15:49 else seq(0, 100, by = 1)
        Fv <- vapply(grid, function(gv) sum(ws[x <= gv]), numeric(1))   # computed before tibble() (no name masking)
        ecd[[length(ecd) + 1]] <- tibble(period = per, weighting = wt, group = if (g == 1) "SIS only" else "Uninsured",
                                         variable = v, x = grid, F = Fv)
      }
    }
  }
}
write_csv(bind_rows(dens), file.path(OUT, "figdata_ps_density_m2.csv"))
write_csv(bind_rows(ecd), file.path(OUT, "figdata_ecdf_m2.csv"))
message("Hecho datos de figuras")
