## DistGI v2.2.0 shared figure helpers (R + plotgardener + grid)
## Matches the v2.1.0 theme/layout conventions; adds mm-grid primitives and an
## exact-width Arial vector math engine (body >= 8 pt, scripts >= 6.2 pt).
suppressMessages({
  library(ggplot2)
  library(plotgardener)
  library(dplyr)
  library(tidyr)
  library(grid)
  library(scales)
  library(ggdist)
})

source("scripts/R/theme_distgi.R")
source("scripts/R/layout_pg.R")

DATA <- "../../results/tables_v2"
OLD  <- "../../results/tables"
OUT_MAIN <- "final"
OUT_SUPP <- "supplementary"
OUT_SD   <- "../source_data"

read_v2  <- function(nm) read.delim(file.path(DATA, paste0(nm, ".tsv")), check.names = FALSE, stringsAsFactors = FALSE)
read_old <- function(nm) read.delim(file.path(OLD,  paste0(nm, ".tsv")), check.names = FALSE, stringsAsFactors = FALSE)
read_any <- function(nm) {
  for (d in c(DATA, OLD, OUT_SD)) {
    p <- file.path(d, paste0(nm, ".tsv"))
    if (file.exists(p)) return(read.delim(p, check.names = FALSE, stringsAsFactors = FALSE))
  }
  stop("frozen table not found: ", nm)
}

## Unified publication theme: base = 9.2 -> axis text 8.2 pt, legend 8.2 pt (>= 8 pt)
theme_v22 <- function(base = 9.2) {
  theme_distgi(base = base) +
    theme(
      axis.text = element_text(size = base - 1.0, colour = DISTGI$ink),
      axis.title = element_text(size = base, colour = DISTGI$ink),
      legend.position = "top",
      legend.justification = "center",
      legend.direction = "horizontal",
      legend.text = element_text(size = base - 1.0, colour = DISTGI$ink),
      legend.key.size = unit(3.0, "mm"),
      legend.key.height = unit(3.0, "mm"),
      legend.margin = margin(0, 0, 1.5, 0, unit = "mm"),
      legend.box.margin = margin(0, 0, 0.5, 0, unit = "mm"),
      legend.spacing.x = unit(2.5, "mm"),
      plot.margin = margin(0.5, 1.5, 0.5, 0.5, unit = "mm")
    )
}

fmt_minus <- function(x) gsub("-", "\u2212", x, fixed = TRUE)
lbl_minus <- function(x) fmt_minus(format(x, trim = TRUE, scientific = FALSE))

DS_COLS <- c(Norman = DISTGI$norman, Replogle = DISTGI$replogle, Wessels = DISTGI$wessels)
BY_COLS <- c(BY = DISTGI$norman, BH = "#B3D0E2")

## ---- mm page primitives (top-left origin, converted to grid bottom-up) -----
PAGE <- new.env(parent = emptyenv())
PAGE$H <- 100
mm_y <- function(y) unit(PAGE$H - y, "mm")

g_line <- function(x0, y0, x1, y1, col = DISTGI$border, lwd = 0.65, lty = 1) {
  grid.segments(unit(x0, "mm"), mm_y(y0), unit(x1, "mm"), mm_y(y1),
                gp = gpar(col = col, lwd = lwd, lty = lty))
}
g_rrect <- function(x_left, y_top, w, h, fill = NA, col = DISTGI$norman, lwd = 0.75, lty = 1, r = 2.2) {
  grid.roundrect(x = unit(x_left + w / 2, "mm"), y = mm_y(y_top + h / 2),
                 width = unit(w, "mm"), height = unit(h, "mm"), r = unit(r, "mm"),
                 gp = gpar(fill = fill, col = col, lwd = lwd, lty = lty))
}
g_rect <- function(x_left, y_top, w, h, fill = NA, col = DISTGI$border, lwd = 0.6, lty = 1) {
  grid.rect(x = unit(x_left + w / 2, "mm"), y = mm_y(y_top + h / 2),
            width = unit(w, "mm"), height = unit(h, "mm"),
            gp = gpar(fill = fill, col = col, lwd = lwd, lty = lty))
}
g_txt <- function(label, x, y, size = 8.2, col = DISTGI$ink, face = "plain",
                  just = c("left", "center")) {
  grid.text(label, x = unit(x, "mm"), y = mm_y(y), just = just,
            gp = gpar(fontfamily = "Arial", fontsize = size, fontface = face, col = col))
}
g_node <- function(cx, cy, lab, shared = FALSE, rad = 4.0) {
  fill <- if (shared) "#E5F2F8" else "#F8FAFC"
  col  <- if (shared) DISTGI$norman else "#94A3B8"
  lwd  <- if (shared) 1.55 else 0.90
  tcol <- if (shared) DISTGI$norman else DISTGI$ink
  grid.circle(x = unit(cx, "mm"), y = mm_y(cy), r = unit(rad, "mm"),
              gp = gpar(fill = fill, col = col, lwd = lwd))
  grid.text(lab, x = unit(cx, "mm"), y = mm_y(cy), just = c("center", "center"),
            gp = gpar(fontfamily = "Arial", fontsize = 8.4, fontface = "plain", col = tcol))
}
g_curve_arrow <- function(xs, ys, col, lwd = 1.15) {
  t <- seq(0, 1, length.out = 50)
  bx <- (1 - t)^3 * xs[1] + 3 * (1 - t)^2 * t * xs[2] + 3 * (1 - t) * t^2 * xs[3] + t^3 * xs[4]
  by <- (1 - t)^3 * ys[1] + 3 * (1 - t)^2 * t * ys[2] + 3 * (1 - t) * t^2 * ys[3] + t^3 * ys[4]
  grid.lines(unit(bx, "mm"), mm_y(by), gp = gpar(col = col, lwd = lwd, lineend = "round"),
             arrow = arrow(length = unit(1.55, "mm"), angle = 28, type = "open"))
}
g_rot_ellipse <- function(cx, cy, rx, ry, deg, fill, col, lwd = 0.85) {
  th_seq <- seq(0, 2 * pi, length.out = 120)
  rad <- deg * pi / 180
  ex <- cx + rx * cos(th_seq) * cos(rad) - ry * sin(th_seq) * sin(rad)
  ey <- cy + rx * cos(th_seq) * sin(rad) + ry * sin(th_seq) * cos(rad)
  grid.polygon(unit(ex, "mm"), mm_y(ey), gp = gpar(fill = fill, col = col, lwd = lwd))
}
g_bracket <- function(x0, x1, y, depth = 1.6, col = DISTGI$gray, lwd = 0.7) {
  grid.lines(unit(c(x0, x0, x1, x1), "mm"),
             mm_y(c(y, y + depth, y + depth, y)),
             gp = gpar(col = col, lwd = lwd, lineend = "round"))
}

## ---- Arial vector math engine (from fig1_main.R, generalised with PAGE$H) --
txt_w <- function(s, sz, face = "plain") {
  convertWidth(grobWidth(textGrob(s, gp = gpar(fontfamily = "Arial", fontsize = sz, fontface = face))),
               "mm", valueOnly = TRUE)
}
t_rm   <- function(s) list(k = "txt", s = s, face = "plain")
t_it   <- function(s) list(k = "txt", s = s, face = "italic")
t_sp   <- function(mm) list(k = "sp", w = mm)
t_sub  <- function(s, it = FALSE) list(k = "sub", s = s, face = if (it) "italic" else "plain")
t_ss   <- function(sub, sup, sub_it = FALSE, sup_it = FALSE) {
  list(k = "ss", sub = sub, sup = sup,
       sub_f = if (sub_it) "italic" else "plain",
       sup_f = if (sup_it) "italic" else "plain")
}
t_hat  <- function(s) list(k = "hat", s = s)
t_prop <- function()  list(k = "prop")
t_sqrt <- function(inner) list(k = "sqrt", inner = inner)
t_frac <- function(num, den, scale = 0.94) list(k = "frac", num = num, den = den, scale = scale)

sub_sz_for <- function(sz) min(7.2, max(6.2, round(sz * 0.70, 2)))

math_w <- function(toks, sz) {
  ssz <- sub_sz_for(sz)
  w <- 0
  for (tk in toks) {
    if (tk$k == "txt")  w <- w + txt_w(tk$s, sz, tk$face)
    if (tk$k == "sp")   w <- w + tk$w
    if (tk$k == "sub")  w <- w + txt_w(tk$s, ssz, tk$face) + 0.12
    if (tk$k == "ss")   w <- w + max(txt_w(tk$sub, ssz, tk$sub_f), txt_w(tk$sup, ssz, tk$sup_f) + 0.40) + 0.18
    if (tk$k == "hat")  w <- w + txt_w(tk$s, sz, "italic") + 0.10
    if (tk$k == "prop") w <- w + 3.1 * (sz / 9.5)
    if (tk$k == "sqrt") w <- w + 2.35 * (sz / 9.5) + math_w(tk$inner, sz) + 0.75
    if (tk$k == "frac") {
      fsz <- max(8.0, round(sz * tk$scale, 2))
      w <- w + max(math_w(tk$num, fsz), math_w(tk$den, fsz)) + 1.4
    }
  }
  w
}

g_math <- function(x, y, toks, sz = 9.0, col = DISTGI$ink, align = "left") {
  tot_w <- math_w(toks, sz)
  cx <- if (align == "center") x - tot_w / 2 else if (align == "right") x - tot_w else x
  ssz <- sub_sz_for(sz)
  sc  <- sz / 9.5
  for (tk in toks) {
    if (tk$k == "txt") {
      grid.text(tk$s, x = unit(cx, "mm"), y = mm_y(y), just = c("left", "center"),
                gp = gpar(fontfamily = "Arial", fontsize = sz, fontface = tk$face, col = col))
      cx <- cx + txt_w(tk$s, sz, tk$face)
    } else if (tk$k == "sp") {
      cx <- cx + tk$w
    } else if (tk$k == "sub") {
      grid.text(tk$s, x = unit(cx, "mm"), y = mm_y(y + 0.88 * sc), just = c("left", "center"),
                gp = gpar(fontfamily = "Arial", fontsize = ssz, fontface = tk$face, col = col))
      cx <- cx + txt_w(tk$s, ssz, tk$face) + 0.12
    } else if (tk$k == "ss") {
      w1 <- txt_w(tk$sub, ssz, tk$sub_f); w2 <- txt_w(tk$sup, ssz, tk$sup_f)
      sub_dy <- if (tk$sup == "*") 0.92 * sc else 1.22 * sc
      grid.text(tk$sub, x = unit(cx, "mm"), y = mm_y(y + sub_dy), just = c("left", "center"),
                gp = gpar(fontfamily = "Arial", fontsize = ssz, fontface = tk$sub_f, col = col))
      sup_dx <- if (tk$sup == "*") 0.28 * sc else 0.48 * sc
      sup_dy <- if (tk$sup == "*") -0.78 * sc else -1.30 * sc
      grid.text(tk$sup, x = unit(cx + sup_dx, "mm"), y = mm_y(y + sup_dy), just = c("left", "center"),
                gp = gpar(fontfamily = "Arial", fontsize = ssz, fontface = tk$sup_f, col = col))
      cx <- cx + max(w1, w2 + 0.40) + 0.18
    } else if (tk$k == "hat") {
      w <- txt_w(tk$s, sz, "italic")
      grid.text(tk$s, x = unit(cx, "mm"), y = mm_y(y), just = c("left", "center"),
                gp = gpar(fontfamily = "Arial", fontsize = sz, fontface = "italic", col = col))
      hx <- cx + w * 0.58
      hw <- max(0.85, min(1.05, w * 0.52))
      grid.lines(unit(c(hx - hw, hx, hx + hw), "mm"),
                 mm_y(c(y - 1.72 * sc, y - 2.34 * sc, y - 1.72 * sc)),
                 gp = gpar(col = col, lwd = 0.72, lineend = "round", linejoin = "mitre"))
      cx <- cx + w + 0.10
    } else if (tk$k == "prop") {
      pw <- 3.1 * sc
      pcx <- cx + pw * 0.52
      tt <- seq(0.22 * pi, 1.78 * pi, length.out = 55)
      px <- pcx + 1.32 * sc * cos(tt)
      py <- y + 0.74 * sc * sin(2 * tt)
      grid.lines(unit(px, "mm"), mm_y(py), gp = gpar(col = col, lwd = 0.78, lineend = "round"))
      cx <- cx + pw
    } else if (tk$k == "sqrt") {
      iw <- math_w(tk$inner, sz)
      hw <- 2.35 * sc
      rx <- c(cx + 0.05, cx + 0.50 * sc, cx + 1.12 * sc, cx + hw - 0.15 * sc, cx + hw + iw + 0.55)
      ry <- c(y + 0.15 * sc, y - 0.12 * sc, y + 1.42 * sc, y - 1.94 * sc, y - 1.94 * sc)
      grid.lines(unit(rx, "mm"), mm_y(ry),
                 gp = gpar(col = col, lwd = 0.72, lineend = "butt", linejoin = "mitre"))
      g_math(cx + hw + 0.25, y, tk$inner, sz = sz, col = col, align = "left")
      cx <- cx + hw + iw + 0.75
    } else if (tk$k == "frac") {
      fsz <- max(8.0, round(sz * tk$scale, 2))
      wn <- math_w(tk$num, fsz); wd <- math_w(tk$den, fsz)
      fw <- max(wn, wd) + 1.6
      g_line(cx + 0.1, y, cx + fw - 0.1, y, col = col, lwd = 0.65)
      g_math(cx + fw / 2, y - 2.30 * sc, tk$num, sz = fsz, col = col, align = "center")
      g_math(cx + fw / 2, y + 3.18 * sc, tk$den, sz = fsz, col = col, align = "center")
      cx <- cx + fw
    }
  }
  invisible(tot_w)
}
