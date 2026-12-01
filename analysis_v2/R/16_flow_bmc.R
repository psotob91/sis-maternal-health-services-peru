# analysis_v2 — step 16: STROBE flow diagram (Fig. 1) formatted for BMC Health Services Research.
# Reads results_v2/manuscript/flow_m2.csv only; writes fig1_flow_m2.pdf (vector, embedded fonts) and
# fig1_flow_m2.png (300 dpi), 170 mm wide. Boxes and connectors are drawn in millimetre coordinates
# so that every arrow starts and ends exactly on a box edge. No title or legend inside the image.

source(here::here("analysis_v2", "R", "00_setup.R"))
suppressPackageStartupMessages({ library(ggplot2) })
OUT <- file.path(RES_DIR, "manuscript")
FONT <- "Arial"
PT <- 7.2                     # body text size in points
SZ <- PT / .pt                 # ggplot text size (mm)
LW <- 0.4                      # line width (mm) ~ 1.1 pt
W <- 170                       # figure width (mm)

flow <- read_csv(file.path(OUT, "flow_m2.csv"), show_col_types = FALSE)
fmt <- function(x) formatC(x, format = "d", big.mark = ",")
g <- function(per, step, grp = "All", col = "n") {
  v <- flow[[col]][flow$period == per & flow$step_no == step & flow$group == grp]
  stopifnot(length(v) == 1, !is.na(v))
  v
}

# ---- box contents per period ---------------------------------------------------------------
boxes_for <- function(per) {
  list(
    b1 = sprintf("Live births in the\n5 years before\nthe interview\nn = %s", fmt(g(per, 1))),
    e1 = sprintf("Excluded (n = %s)\n• Not the most recent birth: %s\n• Mother aged 12–14 years: %s\n• Foreign mother tongue: %s",
                 fmt(g(per, 2, col = "n_excluded") + g(per, 4, col = "n_excluded") + g(per, 5, col = "n_excluded")),
                 fmt(g(per, 2, col = "n_excluded")), fmt(g(per, 4, col = "n_excluded")), fmt(g(per, 5, col = "n_excluded"))),
    b2 = sprintf("Most recent births\nof women aged\n15–49 years\nn = %s", fmt(g(per, 5))),
    e2 = sprintf("Excluded (n = %s)\n• Child older than 12 months", fmt(g(per, 6, col = "n_excluded"))),
    b3 = sprintf("Child aged ≤12 months\n(alive or deceased)\nn = %s", fmt(g(per, 6))),
    e3 = sprintf("Excluded (n = %s)\n• Other insurance, SIS with\n   another insurance, or\n   insurance not reported", fmt(g(per, 7, col = "n_excluded"))),
    b4 = sprintf("Study population\nn = %s", fmt(g(per, 8))),
    s1 = sprintf("SIS only\nn = %s\nTelephone interview*: %s\nChild deceased: %s",
                 fmt(g(per, 9.1, "SIS only")), fmt(g(per, 9.2, "SIS only")), fmt(g(per, 9.3, "SIS only"))),
    s2 = sprintf("Uninsured\nn = %s\nTelephone interview*: %s\nChild deceased: %s",
                 fmt(g(per, 9.1, "Uninsured")), fmt(g(per, 9.2, "Uninsured")), fmt(g(per, 9.3, "Uninsured")))
  )
}

# ---- geometry (mm) ---------------------------------------------------------------------------
# Each period occupies half the width. Main boxes on the left of the half, exclusion boxes on the right.
HALF <- W / 2
MAIN_W <- 35; EXCL_W <- 45; GAP <- 3
H_MAIN <- 17; H_E1 <- 19; H_E2 <- 9; H_E3 <- 17; H_B4 <- 10; H_SUB <- 17
y_b1 <- 182; y_e1 <- 160; y_b2 <- 138; y_e2 <- 119; y_b3 <- 100; y_e3 <- 78; y_b4 <- 56; y_sub <- 30
HEIGHT <- 200

layout_for <- function(per, x0) {
  b <- boxes_for(per)
  xm <- x0 + 1 + MAIN_W / 2                     # centre of the main column
  xe <- x0 + 1 + MAIN_W + GAP + EXCL_W / 2      # centre of the exclusion column
  sw <- (MAIN_W + GAP + EXCL_W - GAP) / 2       # width of each subgroup box
  xs1 <- x0 + 1 + sw / 2; xs2 <- x0 + 1 + sw + GAP + sw / 2
  rect <- tribble(
    ~id,  ~xc, ~yc,  ~w,     ~h,     ~label, ~kind,
    "b1", xm,  y_b1, MAIN_W, H_MAIN, b$b1,   "main",
    "e1", xe,  y_e1, EXCL_W, H_E1,   b$e1,   "excl",
    "b2", xm,  y_b2, MAIN_W, H_MAIN, b$b2,   "main",
    "e2", xe,  y_e2, EXCL_W, H_E2,   b$e2,   "excl",
    "b3", xm,  y_b3, MAIN_W, H_MAIN, b$b3,   "main",
    "e3", xe,  y_e3, EXCL_W, H_E3,   b$e3,   "excl",
    "b4", xm,  y_b4, MAIN_W, H_B4,   b$b4,   "final",
    "s1", xs1, y_sub, sw,    H_SUB,  b$s1,   "sub",
    "s2", xs2, y_sub, sw,    H_SUB,  b$s2,   "sub"
  ) %>% mutate(period = per)
  top <- function(id) rect$yc[rect$id == id] + rect$h[rect$id == id] / 2
  bot <- function(id) rect$yc[rect$id == id] - rect$h[rect$id == id] / 2
  left <- function(id) rect$xc[rect$id == id] - rect$w[rect$id == id] / 2
  # vertical trunk b1 -> b2 -> b3 -> b4 with horizontal branches to the exclusion boxes
  seg <- tribble(
    ~x, ~y, ~xend, ~yend, ~arrow,
    xm, bot("b1"), xm, top("b2"), TRUE,
    xm, y_e1, left("e1"), y_e1, TRUE,
    xm, bot("b2"), xm, top("b3"), TRUE,
    xm, y_e2, left("e2"), y_e2, TRUE,
    xm, bot("b3"), xm, top("b4"), TRUE,
    xm, y_e3, left("e3"), y_e3, TRUE,
    # split to the two subgroup boxes
    xm, bot("b4"), xm, (bot("b4") + top("s1")) / 2, FALSE,
    min(xs1, xm), (bot("b4") + top("s1")) / 2, max(xs2, xm), (bot("b4") + top("s1")) / 2, FALSE,
    xs1, (bot("b4") + top("s1")) / 2, xs1, top("s1"), TRUE,
    xs2, (bot("b4") + top("s1")) / 2, xs2, top("s2"), TRUE
  ) %>% mutate(period = per)
  head <- tibble(x = x0 + 1 + (MAIN_W + GAP + EXCL_W) / 2, y = HEIGHT - 4, label = c("2016-2019" = "2016–2019", "2020-2022" = "2020–2022")[per])
  list(rect = rect, seg = seg, head = head)
}

L <- list(layout_for("2016-2019", 0), layout_for("2020-2022", HALF))
rect <- bind_rows(lapply(L, `[[`, "rect"))
seg <- bind_rows(lapply(L, `[[`, "seg"))
head <- bind_rows(lapply(L, `[[`, "head"))

fill_of <- c(main = "white", excl = "white", final = "#EDEDED", sub = "white")
p <- ggplot() +
  geom_rect(data = rect, aes(xmin = xc - w / 2, xmax = xc + w / 2, ymin = yc - h / 2, ymax = yc + h / 2, fill = kind),
            colour = "black", linewidth = LW) +
  geom_text(data = rect %>% filter(kind != "excl"), aes(x = xc, y = yc, label = label),
            size = SZ, family = FONT, lineheight = 0.95) +
  geom_text(data = rect %>% filter(kind == "excl"), aes(x = xc - w / 2 + 1.5, y = yc, label = label),
            size = SZ, family = FONT, lineheight = 0.95, hjust = 0) +
  geom_segment(data = seg %>% filter(!arrow), aes(x = x, y = y, xend = xend, yend = yend), linewidth = LW, lineend = "square") +
  geom_segment(data = seg %>% filter(arrow), aes(x = x, y = y, xend = xend, yend = yend), linewidth = LW,
               arrow = grid::arrow(length = unit(1.6, "mm"), type = "closed"), arrow.fill = "black", linejoin = "mitre") +
  geom_text(data = head, aes(x = x, y = y, label = label), size = (PT + 1.5) / .pt, family = FONT, fontface = "bold") +
  scale_fill_manual(values = fill_of, guide = "none") +
  scale_x_continuous(limits = c(0, W), expand = c(0, 0)) +
  scale_y_continuous(limits = c(y_sub - H_SUB / 2 - 2, HEIGHT), expand = c(0, 0)) +
  coord_fixed() + theme_void()

h_mm <- HEIGHT - (y_sub - H_SUB / 2 - 2)
ggsave(file.path(OUT, "fig1_flow_m2.pdf"), p, width = W, height = h_mm, units = "mm", device = cairo_pdf)
# TIFF for the BMC submission portal (accepts .jpeg, .tiff or .eps): 600 dpi, LZW (lossless)
ggsave(file.path(OUT, "fig1_flow_m2.tif"), p, width = W, height = h_mm, units = "mm", dpi = 600,
       device = ragg::agg_tiff, compression = "lzw", bg = "white")
ggsave(file.path(OUT, "fig1_flow_m2.png"), p, width = W, height = h_mm, units = "mm", dpi = 300,
       device = ragg::agg_png, bg = "white")
message("Fig. 1 written: ", W, " x ", round(h_mm), " mm")
