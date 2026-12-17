# Paso 10: figuras para BMC Health Services Research, análisis principal M2.
# Lee SOLO CSV agregados de results/ y results/manuscript/; escribe PDF vectorial (fuentes
# embebidas, cairo) + PNG 300 dpi, 170 mm de ancho, alto <= 225 mm, sans-serif, líneas >= 0.25 pt,
# sin título ni leyenda dentro de la imagen (van en el manuscrito); claves de símbolos dentro.
#   fig2_effects_forest_m2   forest-tabla: por periodo, columna "RD (95% CI)" + bigotes
#   fig3_robustness_m2       RD (IC) por estimador (IPW principal, IPW sin región natural, AIPW, ebal)
#   figS_love_m2, figS_ps_m2, figS_ecdf_m2 (suplemento)

source(here::here("analysis", "R", "00_setup.R"))
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })
OUT <- file.path(RES_DIR, "manuscript")
FONT <- "Arial"
BLUE <- "#2a78d6"; ORANGE <- "#eb6834"                       # categorical slots 1-2 (validated palette)
OKABE <- c("#000000", "#0072B2", "#E69F00", "#D55E00", "#009E73", "#CC79A7", "#B3B3B3")
LW <- 0.35                                                   # ~1 pt lines (> 0.25 pt minimum)
theme_bmc <- function(base = 7) {
  theme_classic(base_size = base, base_family = FONT) +
    theme(axis.line = element_line(linewidth = LW, colour = "black"), axis.ticks = element_line(linewidth = LW, colour = "black"),
          axis.text = element_text(colour = "black", size = base - 0.5), strip.background = element_blank(),
          strip.text = element_text(face = "bold", size = base), legend.title = element_blank(),
          legend.key.height = unit(3, "mm"), plot.margin = margin(2, 3, 2, 2, "mm"))
}
save_fig <- function(p, name, h) {
  ggsave(file.path(OUT, paste0(name, ".pdf")), p, width = 170, height = h, units = "mm", device = cairo_pdf)
  # TIFF for the BMC submission portal (accepts .jpeg, .tiff or .eps): 600 dpi, LZW (lossless)
  ggsave(file.path(OUT, paste0(name, ".tif")), p, width = 170, height = h, units = "mm", dpi = 600,
         device = ragg::agg_tiff, compression = "lzw", bg = "white")
  ggsave(file.path(OUT, paste0(name, ".png")), p, width = 170, height = h, units = "mm", dpi = 300,
         device = ragg::agg_png, bg = "white")
}

# ---- datos ----------------------------------------------------------------------------------
OUTS <- tribble(~outcome, ~label, ~domain,
  "anc1", ">=1 visit", "Antenatal care (any provider)",
  "anc4", ">=4 visits", "Antenatal care (any provider)",
  "anc6", ">=6 visits", "Antenatal care (any provider)",
  "parto", "Skilled birth attendance", "Childbirth care",
  "fac", "Delivery in a health facility", "Childbirth care",
  "facsk", "Institutional delivery (INEI)", "Childbirth care",
  "pn2", "Within 2 days", "Newborn postnatal check (skilled)",
  "pn7", "Within 7 days", "Newborn postnatal check (skilled)",
  "pn30", "Within 30 days", "Newborn postnatal check (skilled)") %>%
  mutate(label = str_replace(label, ">=", "≥"))
PER <- c("2016-2019" = "2016–2019", "2020-2022" = "2020–2022")
eff <- read_csv(file.path(OUT, "effects_m2_mest.csv"), show_col_types = FALSE)
# Full-precision values (m2_mest.csv, proportions) replace the 2-decimal ones of effects_m2_mest.csv,
# so that the figure is rounded only once and matches the manuscript text and Table S2.
fullp <- read_csv(file.path(RES_DIR, "m2_mest.csv"), show_col_types = FALSE) %>%
  filter(analysis == "M2 (principal)", construct == "Mantenido") %>%
  mutate(k = if_else(outcome == "anc_num", 1, 100)) %>%
  transmute(period, outcome, mu0_f = mu0 * k, mu1_f = mu1 * k, rd_f = rd * k, rd_lo_f = rd_lo * k, rd_hi_f = rd_hi * k)
stopifnot(nrow(fullp) == 20)
eff <- eff %>% left_join(fullp, by = c("period", "outcome")) %>%
  mutate(mu0 = mu0_f, mu1 = mu1_f, rd = rd_f, rd_lo = rd_lo_f, rd_hi = rd_hi_f) %>%
  select(-ends_with("_f"))
stopifnot(!anyNA(eff$rd))
rules <- read_csv(file.path(RES_DIR, "m2_rules.csv"), show_col_types = FALSE)
eff <- eff %>% left_join(rules %>% select(period, outcome, rule), by = c("period", "outcome")) %>%
  mutate(robust = rule != "R2",
         txt = sprintf("%.1f (%.1f to %.1f)%s", rd, rd_lo, rd_hi, if_else(robust, "", "†")),
         txt = if_else(outcome == "anc_num", sprintf("%.2f (%.2f to %.2f)", rd, rd_lo, rd_hi), txt),
         potout = if_else(outcome == "anc_num", sprintf("%.1f → %.1f", mu0, mu1), sprintf("%.1f → %.1f", mu0, mu1)))

# ---- Figure 2: forest-table --------------------------------------------------------------------
build_rows <- function() {
  r <- list(); y <- 0
  for (dm in unique(OUTS$domain)) {
    r[[length(r) + 1]] <- tibble(type = "header", label = dm, outcome = NA_character_)
    r[[length(r) + 1]] <- OUTS %>% filter(domain == dm) %>% transmute(type = "row", label, outcome)
  }
  bind_rows(r) %>% mutate(y = rev(seq_len(n())))
}
rowsA <- build_rows(); nA <- nrow(rowsA)
TXT <- 2.15        # geom_text size (mm) ~ 6.1 pt
ytop <- function(n, first) if (first) n + 2.6 else n + 0.6
col_text <- function(rows, n, var, per, head, first, period_head = NULL) {
  d <- rows %>% left_join(eff %>% filter(period == per) %>% select(outcome, value = all_of(var)), by = "outcome")
  p <- ggplot(d) +
    geom_text(data = d %>% filter(type == "row"), aes(x = 0, y = y, label = value), hjust = 0, size = TXT, family = FONT) +
    scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) + scale_y_continuous(limits = c(0.4, ytop(n, first)), expand = c(0, 0)) +
    theme_void(base_family = FONT) + theme(plot.margin = margin(0, 0, 0, 0))
  if (first) p <- p + annotate("text", x = 0, y = n + 1.05, label = head, hjust = 0, vjust = 0.5, size = TXT, family = FONT,
                               fontface = "bold", lineheight = 0.9)
  if (!is.null(period_head)) p <- p + annotate("text", x = 0, y = n + 2.15, label = period_head, hjust = 0, size = TXT + 0.25,
                                               family = FONT, fontface = "bold")
  p
}
col_label <- function(rows, n, head, first) {
  p <- ggplot(rows) +
    geom_text(aes(x = if_else(type == "header", 0, 0.05), y = y, label = label, fontface = if_else(type == "header", "bold", "plain")),
              hjust = 0, size = TXT, family = FONT) +
    scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) + scale_y_continuous(limits = c(0.4, ytop(n, first)), expand = c(0, 0)) +
    theme_void(base_family = FONT) + theme(plot.margin = margin(0, 0, 0, 0))
  if (first) p <- p + annotate("text", x = 0, y = n + 1.05, label = head, hjust = 0, size = TXT, family = FONT, fontface = "bold")
  p
}
col_plot <- function(rows, n, per, xlim, xlab, breaks, first) {
  d <- rows %>% filter(type == "row") %>% left_join(eff %>% filter(period == per), by = "outcome")
  ggplot(d, aes(y = y)) +
    annotate("segment", x = breaks[breaks != 0], xend = breaks[breaks != 0], y = 0.4, yend = n + 0.5, colour = "grey90", linewidth = 0.25) +
    annotate("segment", x = 0, xend = 0, y = 0.4, yend = n + 0.5, colour = "grey40", linewidth = LW) +
    geom_errorbar(aes(xmin = rd_lo, xmax = rd_hi), width = 0, linewidth = LW, orientation = "y") +
    geom_point(aes(x = rd, shape = robust), size = 1.6, fill = "white", stroke = 0.45) +
    scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 21), guide = "none") +
    scale_x_continuous(limits = xlim, breaks = breaks, expand = c(0, 0)) +
    scale_y_continuous(limits = c(0.4, ytop(n, first)), expand = c(0, 0)) +
    labs(x = xlab, y = NULL) + theme_bmc(6.5) +
    theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(), axis.text.y = element_blank(),
          plot.margin = margin(0, 2.5, 0, 1), axis.title.x = element_text(size = 6, lineheight = 0.9))
}
block <- function(rows, n, xlim, xlab, breaks, first) {
  wrap_plots(
    col_label(rows, n, "Outcome", first),
    col_text(rows, n, "potout", "2016-2019", "Uninsured \u2192\nSIS, %", first, if (first) PER[1]),
    col_text(rows, n, "txt", "2016-2019", "RD (95% CI)", first),
    col_plot(rows, n, "2016-2019", xlim, xlab, breaks, first),
    col_text(rows, n, "potout", "2020-2022", "Uninsured \u2192\nSIS, %", first, if (first) PER[2]),
    col_text(rows, n, "txt", "2020-2022", "RD (95% CI)", first),
    col_plot(rows, n, "2020-2022", xlim, xlab, breaks, first),
    nrow = 1, widths = c(42, 16, 19, 26, 16, 19, 26))
}
rowsB <- tibble(type = "row", label = "Number of antenatal care visits", outcome = "anc_num", y = 1); nB <- 1
A <- block(rowsA, nA, c(-4, 17), "Risk difference\n(percentage points)", c(0, 5, 10, 15), TRUE)
B <- block(rowsB, nB, c(-0.25, 1.6), "Difference in\nnumber of visits", c(0, 0.5, 1, 1.5), FALSE)
key <- wrap_elements(grid::textGrob(
  paste("\u25CF Point estimate (IPW with M-estimation and multiple imputation); bars, 95% CI.",
        "\u25CB \u2020 Not robust to the outcome-model specification (doubly robust estimators include 0)."),
  x = 0, hjust = 0, gp = grid::gpar(fontfamily = FONT, fontsize = 6)))
fig2 <- A / B / key + plot_layout(heights = c(nA + 2.2 + 2.6, nB + 0.2 + 2.6, 0.9))
save_fig(fig2, "fig2_effects_forest_m2", 100)

# ---- Figure 3: robustness ------------------------------------------------------------------------
me <- read_csv(file.path(RES_DIR, "m2_mest.csv"), show_col_types = FALSE)
m1 <- read_csv(file.path(RES_DIR, "m1_mest.csv"), show_col_types = FALSE)
EST <- c("IPW (main analysis)", "IPW, model without natural region", "AIPW, parsimonious outcome model",
         "AIPW, parsimonious + Firth", "AIPW, full outcome model + Firth", "Entropy balancing",
         "AIPW, full outcome model")
map_est <- c("M2 (principal)" = EST[1], "Sens. AIPW parsimonioso" = EST[3], "Sens. AIPW parsimonioso + Firth" = EST[4],
             "Sens. AIPW completo + Firth" = EST[5], "Sens. Entropy balancing" = EST[6], "Sens. AIPW completo" = EST[7])
rob <- bind_rows(
  me %>% filter(analysis %in% names(map_est), construct == "Mantenido") %>% transmute(period, outcome, estimator = map_est[analysis], rd, rd_lo, rd_hi, converged = all_converged),
  m1 %>% filter(startsWith(analysis, "M1"), construct == "Mantenido") %>% transmute(period, outcome, estimator = EST[2], rd, rd_lo, rd_hi, converged = TRUE)) %>%
  mutate(k = if_else(outcome == "anc_num", 1, 100), across(c(rd, rd_lo, rd_hi), ~ .x * k),
         estimator = factor(estimator, EST), period = PER[period])
rob_bin <- rob %>% filter(outcome != "anc_num") %>% left_join(OUTS, by = "outcome") %>%
  mutate(domain = factor(domain, unique(OUTS$domain)), label = factor(label, rev(OUTS$label)),
         yy = as.numeric(label) + (4 - as.numeric(estimator)) * 0.115)
COLS <- setNames(OKABE, EST); SHP <- setNames(c(16, 1, 17, 2, 15, 18, 16), EST)
p3a <- ggplot(rob_bin, aes(y = yy, colour = estimator, shape = estimator)) +
  geom_vline(xintercept = 0, linewidth = LW, colour = "grey40") +
  geom_errorbar(aes(xmin = rd_lo, xmax = rd_hi), width = 0, linewidth = 0.3, orientation = "y") +
  geom_point(aes(x = rd), size = 1.3, stroke = 0.45) +
  geom_text(data = rob_bin %>% filter(!converged), aes(x = rd_hi + 0.6, label = "*"), size = 3, show.legend = FALSE, family = FONT) +
  facet_grid(domain ~ period, scales = "free_y", space = "free_y", switch = "y") +
  scale_y_continuous(breaks = seq_along(levels(rob_bin$label)), labels = levels(rob_bin$label), expand = c(0, 0.45)) +
  scale_colour_manual(values = COLS, drop = FALSE) + scale_shape_manual(values = SHP, drop = FALSE) +
  scale_x_continuous(breaks = seq(-5, 20, 5)) +
  labs(x = "Risk difference (percentage points)", y = NULL) + theme_bmc(7) +
  theme(strip.placement = "outside", strip.text.y.left = element_text(angle = 90, face = "bold", size = 6.5),
        panel.grid.major.x = element_line(colour = "grey90", linewidth = 0.25), legend.position = "none",
        panel.spacing.y = unit(2, "mm"))
rob_num <- rob %>% filter(outcome == "anc_num") %>% mutate(yy = 1 + (4 - as.numeric(estimator)) * 0.115, domain = "Antenatal care")
p3b <- ggplot(rob_num, aes(y = yy, colour = estimator, shape = estimator)) +
  geom_vline(xintercept = 0, linewidth = LW, colour = "grey40") +
  geom_errorbar(aes(xmin = rd_lo, xmax = rd_hi), width = 0, linewidth = 0.3, orientation = "y") +
  geom_point(aes(x = rd), size = 1.3, stroke = 0.45) +
  facet_grid(domain ~ period, switch = "y") +
  scale_y_continuous(breaks = 1, labels = "Number of visits", expand = c(0, 0.45)) +
  scale_colour_manual(values = COLS, drop = FALSE) + scale_shape_manual(values = SHP, drop = FALSE) +
  labs(x = "Difference in number of antenatal care visits", y = NULL) + theme_bmc(7) +
  theme(strip.text.x = element_blank(), panel.grid.major.x = element_line(colour = "grey90", linewidth = 0.25),
        strip.placement = "outside", strip.text.y.left = element_text(angle = 90, face = "bold", size = 6.5),
        legend.position = "bottom", legend.text = element_text(size = 6.5), legend.margin = margin(0, 0, 0, 0)) +
  guides(colour = guide_legend(ncol = 2, byrow = TRUE), shape = guide_legend(ncol = 2, byrow = TRUE))
key3 <- wrap_elements(grid::textGrob("* Firth model did not converge in at least one imputation.", x = 0, hjust = 0,
                                     gp = grid::gpar(fontfamily = FONT, fontsize = 6)))
fig3 <- p3a / p3b / key3 + plot_layout(heights = c(9, 1.1, 0.15))
save_fig(fig3, "fig3_robustness_m2", 215)

# ---- Supplement: love plot ------------------------------------------------------------------------
bal <- read_csv(file.path(OUT, "balance_smd_m2_imp1.csv"), show_col_types = FALSE) %>%
  mutate(group = case_when(str_detect(covariate, "^Maternal age|^Marital|^Mother tongue|^Parity|^Employment") ~ "Mother",
                           str_detect(covariate, "^Wealth|^Education") ~ "Socioeconomic",
                           str_detect(covariate, "^Natural region|^Area") ~ "Area and
natural region",
                           str_detect(covariate, "^Region") ~ "Department",
                           str_detect(covariate, "^Year") ~ "Survey year",
                           TRUE ~ "Child"),
         group = factor(group, c("Mother", "Socioeconomic", "Area and
natural region", "Department", "Survey year", "Child")),
         lab = covariate %>% str_remove("^Region: ") %>% str_replace("Madre De Dios", "Madre de Dios") %>% str_remove(" \\(selva\\)") %>%
           str_replace("^Marital: ", "Marital status: ") %>% str_replace("Wealth \\(within-year percentile\\)", "Wealth index (within-year percentile)") %>%
           str_replace("^Year: ", ""),
         period = PER[period]) %>%
  pivot_longer(c(before, after), names_to = "when", values_to = "smd") %>%
  mutate(when = factor(if_else(when == "before", "Before weighting", "After ATT weighting"), c("Before weighting", "After ATT weighting")),
         asmd = abs(smd))
ord <- bal %>% filter(when == "Before weighting") %>% group_by(group, lab) %>% summarise(m = max(asmd), .groups = "drop") %>%
  mutate(m = if_else(group == "Survey year", -as.numeric(as.character(lab)), m)) %>% arrange(group, m) %>% pull(lab)
bal$lab <- factor(bal$lab, unique(c(ord, setdiff(unique(bal$lab), ord))))
pl <- ggplot(bal, aes(asmd, lab, shape = when, colour = when)) +
  geom_vline(xintercept = 0.1, linetype = 2, linewidth = 0.3, colour = "grey30") +
  geom_point(size = 1.2, stroke = 0.45) +
  facet_grid(group ~ period, scales = "free_y", space = "free_y", switch = "y") +
  scale_shape_manual(values = c(1, 16)) + scale_colour_manual(values = c("grey45", "black")) +
  scale_x_continuous(limits = c(0, 0.9), breaks = seq(0, 0.8, 0.2), expand = c(0, 0.01)) +
  labs(x = "Absolute standardised mean difference", y = NULL) + theme_bmc(6.5) +
  theme(strip.placement = "outside", strip.text.y.left = element_text(angle = 90, size = 6, lineheight = 0.9), legend.position = "top",
        legend.text = element_text(size = 6.5),
        axis.text.y = element_text(size = 5.6), panel.grid.major.y = element_line(colour = "grey93", linewidth = 0.2),
        panel.spacing.y = unit(1.2, "mm"))
save_fig(pl, "figS_love_m2", 225)

# ---- Supplement: PS distribution --------------------------------------------------------------------
psd <- read_csv(file.path(OUT, "figdata_ps_density_m2.csv"), show_col_types = FALSE) %>%
  mutate(weighting = factor(if_else(weighting == "before", "Before weighting (survey weights)", "After ATT weighting"),
                            c("Before weighting (survey weights)", "After ATT weighting")), period = PER[period])
pps <- ggplot(psd, aes(ps, density, colour = group, fill = group)) +
  geom_area(alpha = 0.12, position = "identity", linewidth = 0) + geom_line(linewidth = 0.45) +
  facet_grid(period ~ weighting) + scale_colour_manual(values = c("SIS only" = BLUE, "Uninsured" = ORANGE)) +
  scale_fill_manual(values = c("SIS only" = BLUE, "Uninsured" = ORANGE)) +
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25), labels = c("0", "0.25", "0.50", "0.75", "1"), expand = c(0.01, 0.01)) +
  labs(x = "Propensity score (probability of SIS-only affiliation)", y = "Weighted density") + theme_bmc(7) +
  theme(legend.position = "top", panel.spacing = unit(5, "mm"))
save_fig(pps, "figS_ps_m2", 110)

# ---- Supplement: ECDF ------------------------------------------------------------------------------
ec <- read_csv(file.path(OUT, "figdata_ecdf_m2.csv"), show_col_types = FALSE) %>%
  filter(!(group == "SIS only" & weighting == "after")) %>%
  mutate(series = case_when(group == "SIS only" ~ "SIS only", weighting == "before" ~ "Uninsured, before weighting",
                            TRUE ~ "Uninsured, after ATT weighting"),
         series = factor(series, c("SIS only", "Uninsured, before weighting", "Uninsured, after ATT weighting")),
         variable = factor(if_else(variable == "age", "Maternal age (years)", "Wealth index (within-year weighted percentile)"),
                           c("Maternal age (years)", "Wealth index (within-year weighted percentile)")),
         period = PER[period])
pec <- ggplot(ec, aes(x, F, colour = series, linetype = series)) + geom_step(linewidth = 0.45) +
  facet_grid(period ~ variable, scales = "free_x") +
  scale_colour_manual(values = c(BLUE, ORANGE, ORANGE)) + scale_linetype_manual(values = c("solid", "22", "solid")) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25)) +
  labs(x = NULL, y = "Weighted cumulative proportion") + theme_bmc(7) +
  theme(legend.position = "top", panel.spacing = unit(3, "mm"), legend.key.width = unit(8, "mm"))
save_fig(pec, "figS_ecdf_m2", 120)
message("Hecho figuras BMC")
