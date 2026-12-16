## Fig. 1 | Shared perturbation structure and a four-arm example (2 panels, 180 x 154 mm)
## Native R grid vector primitives + exact-width Arial Italic math engine (pure Arial family embedding).
suppressMessages({library(grid); library(ggplot2); library(ggdist); library(plotgardener); library(ggrastr)})
source("scripts/R/theme_distgi.R"); source("scripts/R/data_loaders.R"); source("scripts/R/layout_pg.R")
H <- 142; BASE <- 9
th <- theme_distgi(base = BASE)

## ---- Panel b data: real four-arm example (SNAI1 + ZBTB10, E2F targets) -----
c4 <- read.delim("data_cache/fig1c_norman_case_cells.tsv", check.names = FALSE)
c4$arm <- factor(as.character(c4$arm), levels = c("NT", "A", "B", "AB"))
c4$grp <- factor(ifelse(c4$arm == "AB", "double", ifelse(c4$arm == "NT", "control", "single")),
                 levels = c("control", "single", "double"))
sd_df <- data.frame(arm = factor(c("NT", "A", "B", "AB"), levels = c("NT", "A", "B", "AB")),
                    grp = c("control", "single", "single", "double"))
sd_df$sd <- as.numeric(tapply(c4$score, c4$arm, sd)[as.character(sd_df$arm)])
sd_df$n  <- as.integer(table(c4$arm)[as.character(sd_df$arm)])
exp_sd <- sd_df$sd[2] * sd_df$sd[3] / sd_df$sd[1]
i_v <- log(sd_df$sd[4]^2 / (sd_df$sd[2]^2 * sd_df$sd[3]^2 / sd_df$sd[1]^2))

p_v <- ggplot(c4, aes(arm, score, fill = grp)) +
  geom_violin(scale = "width", trim = TRUE, colour = NA, alpha = 0.78, width = 0.92) +
  geom_point_rast(data = c4[c4$arm == "NT", ], position = position_jitter(width = 0.12, height = 0, seed = 3),
                  size = 0.18, alpha = 0.08, colour = "#7A869A", raster.dpi = 300) +
  geom_point_rast(data = c4[c4$arm != "NT", ], position = position_jitter(width = 0.12, height = 0, seed = 3),
                  size = 0.28, alpha = 0.22, colour = "#475569", raster.dpi = 300) +
  stat_summary(fun.data = mean_sd, geom = "errorbar", width = 0.18, linewidth = 0.72, colour = DISTGI$ink) +
  geom_point(stat = "summary", fun = mean, size = 1.85, colour = DISTGI$ink) +
  scale_fill_manual(values = c(control = "#7A869A", single = "#CBD5E1", double = DISTGI$accent)) +
  scale_x_discrete(labels = c("NT\n(9,702)", "A\n(372)", "B\n(134)", "AB\n(81)")) +
  labs(x = NULL, y = "program score") + th +
  theme(legend.position = "none", panel.grid.major.x = element_blank())

p_s <- ggplot(sd_df, aes(sd, arm)) +
  geom_segment(aes(x = 0, xend = sd, yend = arm), linewidth = 0.5, colour = DISTGI$light) +
  geom_point(aes(colour = arm == "AB"), size = 2.4) +
  geom_point(data = data.frame(sd = exp_sd, arm = factor("AB", levels = c("NT", "A", "B", "AB"))),
             shape = 18, size = 3.0, colour = DISTGI$pos) +
  annotate("segment", x = exp_sd - 0.005, xend = sd_df$sd[4] + 0.006, y = 4, yend = 4,
           arrow = grid::arrow(length = unit(1.6, "mm"), type = "closed"), linewidth = 0.6, colour = DISTGI$pos) +
  annotate("text", x = 0.265, y = 4.46, hjust = 1, size = fs(8.8), colour = DISTGI$pos, parse = TRUE,
           label = sprintf("italic(I)[V] == \"\u2212%.2f\"", abs(i_v))) +
  annotate("text", x = 0.265, y = 3.50, hjust = 1, size = fs(8.0), colour = DISTGI$pos,
           label = sprintf("SD ratio = %.2f", sd_df$sd[4] / exp_sd)) +
  scale_colour_manual(values = c(`TRUE` = DISTGI$accent, `FALSE` = DISTGI$ink), guide = "none") +
  scale_x_continuous(limits = c(0, 0.275), breaks = c(0, 0.1, 0.2)) +
  coord_cartesian(ylim = c(0.55, 4.7)) +
  labs(x = "SD of program score", y = NULL) + th +
  theme(legend.position = "none", panel.grid.major.y = element_blank())

## ---- Vector grid helpers (top-left mm origin, pure Arial family) -----------
mm_y <- function(y) unit(H - y, "mm")
g_line <- function(x0, y0, x1, y1, col = DISTGI$border, lwd = 0.65, lty = 1) {
  grid.segments(unit(x0, "mm"), mm_y(y0), unit(x1, "mm"), mm_y(y1),
                gp = gpar(col = col, lwd = lwd, lty = lty))
}
g_rrect <- function(x_left, y_top, w, h, fill = NA, col = DISTGI$norman, lwd = 0.75, lty = 1, r = 2.2) {
  grid.roundrect(x = unit(x_left + w / 2, "mm"), y = mm_y(y_top + h / 2),
                 width = unit(w, "mm"), height = unit(h, "mm"), r = unit(r, "mm"),
                 gp = gpar(fill = fill, col = col, lwd = lwd, lty = lty))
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
g_txt <- function(label, x, y, size = 8.2, col = DISTGI$ink, face = "plain", just = c("left", "center")) {
  grid.text(label, x = unit(x, "mm"), y = mm_y(y), just = just,
            gp = gpar(fontfamily = "Arial", fontsize = size, fontface = face, col = col))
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

## ---- LaTeX-grade exact-width Arial vector math engine ----------------------
## Guarantees: real Arial-ItalicMT variables, regular ArialMT operators,
## flush vector hats, authentic LaTeX vinculum radicals, smooth vector prop-to,
## stacked super/subscripts, all body >= 8.0 pt & all scripts in [6.2, 7.2] pt.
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
      # Optical right shift for superscript over leaning italic base (keeps '(' clear of V)
      sup_dx <- if (tk$sup == "*") 0.28 * sc else 0.48 * sc
      sup_dy <- if (tk$sup == "*") -0.78 * sc else -1.30 * sc
      grid.text(tk$sup, x = unit(cx + sup_dx, "mm"), y = mm_y(y + sup_dy), just = c("left", "center"),
                gp = gpar(fontfamily = "Arial", fontsize = ssz, fontface = tk$sup_f, col = col))
      cx <- cx + max(w1, w2 + 0.40) + 0.18
    } else if (tk$k == "hat") {
      w <- txt_w(tk$s, sz, "italic")
      grid.text(tk$s, x = unit(cx, "mm"), y = mm_y(y), just = c("left", "center"),
                gp = gpar(fontfamily = "Arial", fontsize = sz, fontface = "italic", col = col))
      # Crisp flush circumflex centered over the italic top
      hx <- cx + w * 0.58
      hw <- max(0.85, min(1.05, w * 0.52))
      grid.lines(unit(c(hx - hw, hx, hx + hw), "mm"),
                 mm_y(c(y - 1.72 * sc, y - 2.34 * sc, y - 1.72 * sc)),
                 gp = gpar(col = col, lwd = 0.72, lineend = "round", linejoin = "mitre"))
      cx <- cx + w + 0.10
    } else if (tk$k == "prop") {
      # Smooth open-lemniscate proportional-to symbol (zero fallback fonts!)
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
      # Authentic LaTeX radical hook + horizontal vinculum bar hugging lowercase r_a w_a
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

## ---- Mini single-cell distribution visual anchor (bridges Panel a -> b) ----
draw_mini_dists <- function(x0 = 8.0, x1 = 38.0, y_base = 65.5) {
  cx <- (x0 + x1) / 2
  xs <- seq(x0, x1, length.out = 100)
  y_exp <- y_base - 4.8 * exp(-0.5 * ((xs - cx) / 5.4)^2)
  y_obs <- y_base - 8.2 * exp(-0.5 * ((xs - cx) / 2.9)^2)
  grid.polygon(unit(c(x0, xs, x1), "mm"), mm_y(c(y_base, y_exp, y_base)),
               gp = gpar(fill = "#FDEBE8", col = NA))
  grid.polygon(unit(c(x0, xs, x1), "mm"), mm_y(c(y_base, y_obs, y_base)),
               gp = gpar(fill = "#D9F2EC", col = NA))
  set.seed(11)
  dx <- pmin(x1 - 1.0, pmax(x0 + 1.0, rnorm(28, cx, 2.7)))
  dy <- y_base - runif(28, 0.35, 1.40)
  grid.points(unit(dx, "mm"), mm_y(dy), pch = 16, size = unit(0.65, "mm"),
              gp = gpar(col = "#00A087", alpha = 0.45))
  grid.lines(unit(xs, "mm"), mm_y(y_exp), gp = gpar(col = DISTGI$pos, lwd = 0.85, lty = "32"))
  grid.lines(unit(xs, "mm"), mm_y(y_obs), gp = gpar(col = DISTGI$accent, lwd = 1.05))
  g_line(x0, y_base, x1, y_base, col = DISTGI$gray, lwd = 0.55)
  g_line(40.2, y_base - 6.0, 44.2, y_base - 6.0, col = DISTGI$accent, lwd = 1.15)
  g_math(45.2, y_base - 6.0, list(t_it("V"), t_sub("AB")), sz = 8.4, col = DISTGI$accent)
  g_line(40.2, y_base - 1.6, 44.2, y_base - 1.6, col = DISTGI$pos, lwd = 0.95, lty = "32")
  g_math(45.2, y_base - 1.6, list(t_it("V"), t_ss("AB", "(0)")), sz = 8.4, col = DISTGI$pos)
}

## ---- Compose Fig. 1 --------------------------------------------------------
draw_fig1 <- function() {
  ## Panel a letter & section headings (exact 8.5 pt plain matching pg_head across Fig. 1-4)
  pg_head("a", "Shared perturbation arms", 8.0, top = 4.0)
  plotText("Shared estimation errors", x = 65.0,  y = 4.0,  just = c("left", "top"), fontsize = 8.5,
           fontfamily = "Arial", fontcolor = DISTGI$ink, default.units = "mm")
  plotText("Cell allocation",          x = 65.0,  y = 47.6, just = c("left", "top"), fontsize = 8.5,
           fontfamily = "Arial", fontcolor = DISTGI$ink, default.units = "mm")
  plotText("Optimal allocation",       x = 139.0, y = 47.6, just = c("left", "top"), fontsize = 8.5,
           fontfamily = "Arial", fontcolor = DISTGI$ink, default.units = "mm")

  ## Subtle panel-a internal dividers (DISTGI$border #D9E2EC)
  g_line(61.0,  9.2,   61.0, 87.6, col = DISTGI$border, lwd = 0.65)
  g_line(65.0,  44.4, 176.5, 44.4, col = DISTGI$border, lwd = 0.65)
  g_line(136.0, 48.5, 136.0, 87.6, col = DISTGI$border, lwd = 0.60)

  ## ---- Left block: overlapping A+B / A+C contrasts + mini cell dist + math -
  g_txt("A + B contrast", 32.5, 10.6, size = 8.0, col = DISTGI$norman, face = "plain", just = c("center", "center"))
  g_txt("A + C contrast", 32.5, 48.2, size = 8.0, col = DISTGI$norman, face = "plain", just = c("center", "center"))
  g_rrect(8.0, 12.8, 49.0, 20.4, fill = NA, col = DISTGI$norman, lwd = 0.78, lty = "32", r = 2.2)
  g_rrect(8.0, 24.6, 49.0, 20.4, fill = NA, col = DISTGI$norman, lwd = 0.78, lty = "32", r = 2.2)
  g_node(16.8, 19.4, "B",  shared = FALSE, rad = 3.75)
  g_node(47.2, 19.4, "AB", shared = FALSE, rad = 3.75)
  g_node(16.8, 28.9, "NT", shared = TRUE,  rad = 3.75)
  g_node(32.0, 28.9, "A",  shared = TRUE,  rad = 3.75)
  g_node(16.8, 38.4, "C",  shared = FALSE, rad = 3.75)
  g_node(47.2, 38.4, "AC", shared = FALSE, rad = 3.75)

  g_txt("Shared arms: NT, A", 8.0, 52.8, size = 8.0, col = DISTGI$norman, face = "plain")

  # Concrete visual anchor: single-cell spread (V_AB vs multiplicative reference V_AB^(0))
  draw_mini_dists(x0 = 8.0, x1 = 38.0, y_base = 65.2)

  # Authentic LaTeX-style variance interaction definition (2 clean aligned lines)
  g_txt("Variance interaction", 8.0, 69.8, size = 8.5, col = DISTGI$ink, face = "plain")
  g_math(8.0, 76.6, list(
    t_it("I"), t_sub("V"), t_rm(" = log"), t_sp(0.8),
    t_frac(list(t_it("V"), t_sub("AB")), list(t_it("V"), t_ss("AB", "(0)")), scale = 0.92),
    t_rm(","), t_sp(2.4),
    t_it("V"), t_ss("AB", "(0)"), t_rm(" = "),
    t_frac(list(t_it("V"), t_sub("A", TRUE), t_rm(" \u00b7 "), t_it("V"), t_sub("B", TRUE)),
           list(t_it("V"), t_sub("NT")), scale = 0.92)
  ), sz = 8.8, col = DISTGI$ink)

  g_math(11.3, 86.6, list(
    t_rm("= "),
    t_it("\u2113"), t_sub("AB"), t_rm(" \u2212 "),
    t_it("\u2113"), t_sub("A", TRUE), t_rm(" \u2212 "),
    t_it("\u2113"), t_sub("B", TRUE), t_rm(" + "),
    t_it("\u2113"), t_sub("NT"),
    t_sp(2.6), t_rm("("), t_it("\u2113"), t_sub("a", TRUE), t_rm(" = log "), t_it("V"), t_sub("a", TRUE), t_rm(")")
  ), sz = 8.5, col = DISTGI$ink)

  ## ---- Top-right block: shared estimation error fork + covariance ellipse --
  g_txt("Arm A", 65.0, 17.6, size = 8.4, col = DISTGI$pos, face = "plain")
  g_math(65.0, 23.2, list(t_it("e"), t_sub("A", TRUE), t_rm(" = +\u03b4")), sz = 9.2, col = DISTGI$pos)
  g_curve_arrow(c(80.6, 85.2, 89.2, 95.0), c(22.6, 18.8, 17.4, 17.4), col = DISTGI$accent, lwd = 1.2)
  g_curve_arrow(c(80.6, 85.2, 89.2, 95.0), c(22.6, 26.4, 30.6, 30.6), col = DISTGI$pos,    lwd = 1.2)

  g_txt("Single-arm effect", 97.6, 14.4, size = 8.2, col = DISTGI$accent, face = "plain")
  g_math(97.6, 20.2, list(t_rm("\u0394"), t_hat("S"), t_sub("A", TRUE), t_rm(" = +\u03b4")),
         sz = 9.2, col = DISTGI$accent)
  g_txt("Variance interaction", 97.6, 27.4, size = 8.2, col = DISTGI$pos, face = "plain")
  g_math(97.6, 33.2, list(t_rm("\u0394"), t_hat("I"), t_sub("V"), t_rm(" = \u2212\u03b4")),
         sz = 9.2, col = DISTGI$pos)

  # Clean closed-form negative covariance equation (flush hats, real italics)
  g_math(65.0, 40.4, list(
    t_rm("Cov("), t_hat("S"), t_sub("A", TRUE), t_rm(", "), t_hat("I"), t_sub("V"),
    t_rm(") = \u2212Var("), t_it("e"), t_sub("A", TRUE),
    t_rm(") \u2212 Var("), t_it("e"), t_sub("NT"), t_rm(")")
  ), sz = 8.8, col = DISTGI$ink)

  # Negative-covariance schematic ellipse (shifted left to sit cohesively beside fork & above right col)
  ecx <- 149.2; ecy <- 22.4
  g_rot_ellipse(ecx, ecy, 11.4, 3.15, deg = 35, fill = "#E5F2F8", col = DISTGI$norman, lwd = 0.85)
  g_line(ecx - 12.2, ecy, ecx + 12.2, ecy, col = DISTGI$gray, lwd = 0.65)
  g_line(ecx, ecy - 10.0, ecx, ecy + 10.0, col = DISTGI$gray, lwd = 0.65)
  g_line(ecx - 8.8, ecy - 6.1, ecx + 8.8, ecy + 6.1, col = DISTGI$norman, lwd = 0.85, lty = "32")
  g_txt("e", ecx - 1.5, ecy - 12.4, size = 8.6, col = DISTGI$ink, face = "italic", just = c("left", "center"))
  g_txt("I", ecx + 0.1, ecy - 11.7, size = 6.3, col = DISTGI$ink, face = "italic", just = c("left", "center"))
  g_txt("V", ecx + 0.8, ecy - 11.1, size = 6.1, col = DISTGI$ink, face = "plain",  just = c("left", "center"))
  g_txt("e", ecx + 13.2, ecy - 0.1, size = 8.6, col = DISTGI$ink, face = "italic", just = c("left", "center"))
  g_txt("S", ecx + 14.8, ecy + 0.6, size = 6.3, col = DISTGI$ink, face = "italic", just = c("left", "center"))
  g_txt("A", ecx + 16.2, ecy + 1.2, size = 6.1, col = DISTGI$ink, face = "italic", just = c("left", "center"))
  g_txt("opposite signs \u2192", ecx, 36.6, size = 8.0, col = DISTGI$norman, face = "plain", just = c("center", "center"))
  g_txt("apparent buffering",     ecx, 40.4, size = 8.0, col = DISTGI$norman, face = "plain", just = c("center", "center"))

  ## ---- Bottom-right block: equal vs reuse-based bars + clean optimal rule --
  g_txt("Arm", 65.0, 55.2, size = 8.0, col = DISTGI$ink)
  g_math(74.8, 55.2, list(t_it("r"), t_sub("a", TRUE)), sz = 8.6, col = DISTGI$ink, align = "center")
  g_txt("Equal (%)",       80.2, 55.2, size = 8.0, col = DISTGI$ink)
  g_txt("Reuse-based (%)", 105.6, 55.2, size = 8.0, col = DISTGI$ink)

  arms <- c("NT", "A", "B", "C", "AB", "AC")
  rs   <- c(2, 2, 1, 1, 1, 1)
  eq_f <- rep(1 / 6, 6)
  ru_f <- sqrt(rs) / sum(sqrt(rs))
  sc   <- 74.0
  ys   <- 60.8 + (0:5) * 3.85
  for (i in seq_along(arms)) {
    g_txt(arms[i], 65.0, ys[i], size = 8.0, col = DISTGI$ink)
    g_txt(as.character(rs[i]), 74.8, ys[i], size = 8.0, col = DISTGI$ink, just = c("center", "center"))
    grid.roundrect(x = unit(80.2 + eq_f[i] * sc / 2, "mm"), y = mm_y(ys[i]),
                   width = unit(eq_f[i] * sc, "mm"), height = unit(2.35, "mm"), r = unit(0.25, "mm"),
                   gp = gpar(fill = "#CBD5E1", col = NA))
    bcol <- if (rs[i] > 1) DISTGI$norman else "#CBD5E1"
    grid.roundrect(x = unit(105.6 + ru_f[i] * sc / 2, "mm"), y = mm_y(ys[i]),
                   width = unit(ru_f[i] * sc, "mm"), height = unit(2.35, "mm"), r = unit(0.25, "mm"),
                   gp = gpar(fill = bcol, col = NA))
  }
  g_txt("16.7%", 80.2 + eq_f[1] * sc + 1.2, ys[1], size = 8.0, col = DISTGI$gray)
  g_txt("20.7%", 105.6 + ru_f[1] * sc + 1.2, ys[1], size = 8.0, col = DISTGI$norman, face = "plain")
  g_txt("14.6%", 105.6 + ru_f[3] * sc + 1.2, ys[3], size = 8.0, col = DISTGI$gray)

  for (x0 in c(80.2, 105.6)) {
    g_line(x0, 83.2, x0 + 18.0, 83.2, col = DISTGI$gray, lwd = 0.55)
    for (tv in c(0, 10, 20)) {
      tx <- x0 + (tv / 100) * sc
      g_line(tx, 83.2, tx, 84.0, col = DISTGI$gray, lwd = 0.55)
      g_txt(as.character(tv), tx, 86.8, size = 8.0, col = DISTGI$ink, just = c("center", "center"))
    }
  }

  ## Far-right: Optimal allocation (matched 8.0 mm label->formula rhythm & clean r_a w_a spacing)
  g_math(139.0, 57.6, list(
    t_it("n"), t_ss("a", "*", sub_it = TRUE),
    t_sp(1.3), t_prop(), t_sp(1.5),
    t_sqrt(list(t_it("r"), t_sub("a", TRUE), t_sp(1.0), t_it("w"), t_sub("a", TRUE)))
  ), sz = 10.2, col = DISTGI$ink)

  g_txt("Reuse-only baseline", 139.0, 70.6, size = 8.0, col = DISTGI$norman, face = "plain")
  g_math(139.0, 78.6, list(
    t_it("n"), t_ss("a", "reuse", sub_it = TRUE),
    t_sp(1.3), t_prop(), t_sp(1.5),
    t_sqrt(list(t_it("r"), t_sub("a", TRUE)))
  ), sz = 10.2, col = DISTGI$norman)

  ## ---- Panel b: real four-arm example (SNAI1 + ZBTB10, E2F targets, Norman) -
  pg_head("b", "SNAI1 + ZBTB10 (E2F targets, Norman)", 8.0, top = 92.5)
  # Clean legend strictly BELOW panel title and centered ABOVE right lollipop plot
  ly <- 98.4
  w_obs <- txt_w("AB observed", 8.0, "plain")
  w_exp <- txt_w("Multiplicative reference", 8.0, "plain")
  sym_g <- 2.2; mid_g <- 4.2
  tot_l <- sym_g + w_obs + mid_g + sym_g + w_exp
  lx0   <- 144.8 - tot_l / 2
  grid.points(unit(lx0, "mm"), mm_y(ly), pch = 16, size = unit(2.1, "mm"),
              gp = gpar(col = DISTGI$accent, fill = DISTGI$accent))
  g_txt("AB observed", lx0 + sym_g, ly, size = 8.0, col = DISTGI$ink, face = "plain")
  lx2 <- lx0 + sym_g + w_obs + mid_g
  grid.points(unit(lx2, "mm"), mm_y(ly), pch = 18, size = unit(2.5, "mm"),
              gp = gpar(col = DISTGI$pos, fill = DISTGI$pos))
  g_txt("Multiplicative reference", lx2 + sym_g, ly, size = 8.0, col = DISTGI$ink, face = "plain")

  pg_panel(p_v, 7.5,   101.2, 99.0, 38.2)
  pg_panel(p_s, 111.5, 101.2, 62.5, 38.2)
}

out_pdf <- "final/fig1.pdf"; dir.create("final", showWarnings = FALSE, recursive = TRUE)
pg_render_both(out_pdf, "final/fig1.png", 180, H, draw_fig1)
pg_source_data(list(cells = c4[, c("arm", "score")], sd = sd_df), "../source_data/SourceData_Fig1.xlsx")
cat("fig1 ok\n")
