## Fig. 1 (v2.2.0) | The four-arm reference for variance interactions (2 panels, 180 x 150 mm)
## Panel a: schematic (four-arm contrasts, multiplicative reference + labelled interaction
## formula, shared-error coupling ellipse with estimation-error axes, allocation preview).
## Panel b: observed data (Norman SNAI1 + ZBTB10, E2F targets).
suppressMessages({library(grid); library(ggplot2); library(ggdist); library(plotgardener); library(ggrastr)})
source("scripts/v22_helpers.R")

H <- 150
th <- theme_distgi(base = 9)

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
  scale_x_discrete(labels = c("NT\n(9,702)", "A = SNAI1\n(372)", "B = ZBTB10\n(134)", "AB\n(81)")) +
  labs(x = NULL, y = "program score") + th +
  theme(legend.position = "none", panel.grid.major.x = element_blank())

p_s <- ggplot(sd_df, aes(sd, arm)) +
  geom_segment(aes(x = 0, xend = sd, yend = arm), linewidth = 0.5, colour = DISTGI$light) +
  geom_point(aes(colour = arm == "AB"), size = 2.4) +
  geom_point(data = data.frame(sd = exp_sd, arm = factor("AB", levels = c("NT", "A", "B", "AB"))),
             shape = 18, size = 3.0, colour = DISTGI$pos) +
  annotate("segment", x = exp_sd - 0.005, xend = sd_df$sd[4] + 0.006, y = 4, yend = 4,
           arrow = grid::arrow(length = unit(1.6, "mm"), type = "closed"), linewidth = 0.6, colour = DISTGI$pos) +
  annotate("text", x = 0.272, y = 4.88, hjust = 1, size = fs(8.6), colour = DISTGI$pos, parse = TRUE,
           label = sprintf("italic(I)[V] == \"\u2212%.2f\"", abs(i_v))) +
  annotate("text", x = sd_df$sd[4], y = 4.42, hjust = 0.5, size = fs(8.0), colour = DISTGI$accent,
           label = sprintf("%.3f", sd_df$sd[4])) +
  annotate("text", x = exp_sd, y = 4.42, hjust = 0.5, size = fs(8.0), colour = DISTGI$pos,
           label = sprintf("%.3f", exp_sd)) +
  annotate("text", x = sd_df$sd[1] + 0.004, y = 1.34, hjust = 0, size = fs(8.0), colour = DISTGI$ink,
           label = sprintf("%.3f", sd_df$sd[1])) +
  annotate("text", x = 0.272, y = 3.55, hjust = 1, size = fs(8.0), colour = DISTGI$pos,
           label = sprintf("SD ratio = %.2f", sd_df$sd[4] / exp_sd)) +
  scale_colour_manual(values = c(`TRUE` = DISTGI$accent, `FALSE` = DISTGI$ink), guide = "none") +
  scale_x_continuous(limits = c(0, 0.278), breaks = c(0, 0.1, 0.2)) +
  coord_cartesian(ylim = c(0.55, 5.05)) +
  labs(x = "SD of program score", y = NULL) + th +
  theme(legend.position = "none", panel.grid.major.y = element_blank())

## ---- Compose Fig. 1 --------------------------------------------------------
draw_fig1 <- function() {
  PAGE$H <- H

  ## Panel a letter & title (schematic clearly labelled apart from observed data)
  pg_head("a", "Four-arm reference, shared errors and allocation (schematic)", 8.0, top = 4.0)

  ## Panel-a dividers
  g_line(61.0, 10.0, 61.0, 46.8, col = DISTGI$border, lwd = 0.65)
  g_line(61.0, 49.9, 176.5, 49.9, col = DISTGI$border, lwd = 0.65)
  g_line(142.4, 50.8, 142.4, 90.6, col = DISTGI$border, lwd = 0.60)

  ## ---- Row 1, left: four-arm contrasts sharing NT and A --------------------
  g_txt("A + B contrast", 32.5, 10.6, size = 8.0, col = DISTGI$norman, just = c("center", "center"))
  g_txt("A + C contrast", 32.5, 48.0, size = 8.0, col = DISTGI$norman, just = c("center", "center"))
  g_rrect(8.0, 12.8, 49.0, 20.4, fill = NA, col = DISTGI$norman, lwd = 0.78, lty = "32", r = 2.2)
  g_rrect(8.0, 24.6, 49.0, 20.4, fill = NA, col = DISTGI$norman, lwd = 0.78, lty = "32", r = 2.2)
  g_node(16.8, 19.4, "B",  shared = FALSE, rad = 3.75)
  g_node(47.2, 19.4, "AB", shared = FALSE, rad = 3.75)
  g_node(16.8, 28.9, "NT", shared = TRUE,  rad = 3.75)
  g_node(32.0, 28.9, "A",  shared = TRUE,  rad = 3.75)
  g_node(16.8, 38.4, "C",  shared = FALSE, rad = 3.75)
  g_node(47.2, 38.4, "AC", shared = FALSE, rad = 3.75)
  g_txt("Shared arms: NT, A", 8.0, 52.6, size = 8.0, col = DISTGI$norman, face = "plain")

  ## ---- Row 2, left: multiplicative reference & labelled interaction --------
  ## Quantity names on the left of each formula row.
  w_lab1 <- txt_w("Multiplicative reference", 8.0, "plain")
  g_txt("Multiplicative reference", 8.0, 63.4, size = 8.0, col = DISTGI$ink)
  g_math(8.0 + w_lab1 + 2.0, 63.4, list(
    t_it("V"), t_ss("AB", "(0)"), t_rm(" = "),
    t_frac(list(t_it("V"), t_sub("A", TRUE), t_rm(" \u00b7 "), t_it("V"), t_sub("B", TRUE)),
           list(t_it("V"), t_sub("NT")), scale = 0.92)
  ), sz = 8.8, col = DISTGI$ink)

  w_lab2 <- txt_w("Variance interaction", 8.0, "plain")
  g_txt("Variance interaction", 8.0, 75.4, size = 8.0, col = DISTGI$ink)
  g_math(8.0 + w_lab2 + 2.0, 75.4, list(
    t_it("I"), t_sub("V"), t_rm(" = log"), t_sp(0.8),
    t_frac(list(t_it("V"), t_sub("AB")), list(t_it("V"), t_ss("AB", "(0)")), scale = 0.92)
  ), sz = 8.8, col = DISTGI$ink)

  w_lab3 <- txt_w("Log form", 8.0, "plain")
  g_txt("Log form", 8.0, 86.8, size = 8.0, col = DISTGI$ink)
  g_math(8.0 + w_lab3 + 2.0, 86.8, list(
    t_it("I"), t_sub("V"), t_rm(" = "),
    t_it("\u2113"), t_sub("AB"), t_rm(" \u2212 "),
    t_it("\u2113"), t_sub("A", TRUE), t_rm(" \u2212 "),
    t_it("\u2113"), t_sub("B", TRUE), t_rm(" + "),
    t_it("\u2113"), t_sub("NT")
  ), sz = 8.5, col = DISTGI$ink)

  ## ---- Row 1, right: shared estimation error coupling (schematic) ----------
  g_txt("Error coupling (schematic)", 65.0, 10.6, size = 8.5, col = DISTGI$ink, face = "plain")
  g_txt("Arm A", 65.0, 17.4, size = 8.4, col = DISTGI$pos, face = "plain")
  g_math(65.0, 23.0, list(t_it("e"), t_sub("A", TRUE), t_rm(" = +\u03b4")), sz = 9.2, col = DISTGI$pos)
  g_curve_arrow(c(80.8, 85.4, 89.4, 95.2), c(22.8, 18.6, 17.4, 17.4), col = DISTGI$accent, lwd = 1.2)
  g_curve_arrow(c(80.8, 85.4, 89.4, 95.2), c(22.8, 26.8, 30.8, 30.8), col = DISTGI$pos,    lwd = 1.2)

  g_txt("Single-arm effect", 97.8, 14.4, size = 8.2, col = DISTGI$accent, face = "plain")
  g_math(97.8, 20.3, list(t_rm("\u0394"), t_hat("S"), t_sub("A", TRUE), t_rm(" = +\u03b4")),
         sz = 9.2, col = DISTGI$accent)
  g_txt("Variance interaction", 97.8, 27.4, size = 8.2, col = DISTGI$pos, face = "plain")
  g_math(97.8, 33.3, list(t_rm("\u0394"), t_hat("I"), t_sub("V"), t_rm(" = \u2212\u03b4")),
         sz = 9.2, col = DISTGI$pos)

  g_math(65.0, 41.2, list(
    t_rm("Cov("), t_hat("S"), t_sub("A", TRUE), t_rm(", "), t_hat("I"), t_sub("V"),
    t_rm(") = \u2212Var("), t_it("e"), t_sub("A", TRUE),
    t_rm(") \u2212 Var("), t_it("e"), t_sub("NT"), t_rm(")")
  ), sz = 8.8, col = DISTGI$ink)

  ## Negative-covariance ellipse: axes are estimation errors (schematic)
  ecx <- 150.8; ecy <- 22.8
  g_rot_ellipse(ecx, ecy, 11.4, 3.15, deg = 35, fill = "#E5F2F8", col = DISTGI$norman, lwd = 0.85)
  g_line(ecx - 12.2, ecy, ecx + 12.2, ecy, col = DISTGI$gray, lwd = 0.65)
  g_line(ecx, ecy - 10.0, ecx, ecy + 10.0, col = DISTGI$gray, lwd = 0.65)
  g_line(ecx - 8.8, ecy - 6.1, ecx + 8.8, ecy + 6.1, col = DISTGI$norman, lwd = 0.85, lty = "32")
  ## y-axis label: e_{I_V} (estimation error), x-axis label: e_{S_A}
  g_txt("e", ecx - 1.5, ecy - 12.4, size = 8.6, col = DISTGI$ink, face = "italic", just = c("left", "center"))
  g_txt("I", ecx + 0.1, ecy - 11.7, size = 6.3, col = DISTGI$ink, face = "italic", just = c("left", "center"))
  g_txt("V", ecx + 0.8, ecy - 11.1, size = 6.1, col = DISTGI$ink, face = "plain",  just = c("left", "center"))
  g_txt("e", ecx + 13.2, ecy - 0.1, size = 8.6, col = DISTGI$ink, face = "italic", just = c("left", "center"))
  g_txt("S", ecx + 14.8, ecy + 0.6, size = 6.3, col = DISTGI$ink, face = "italic", just = c("left", "center"))
  g_txt("A", ecx + 16.2, ecy + 1.2, size = 6.1, col = DISTGI$ink, face = "plain",  just = c("left", "center"))
  g_txt("Negative covariance", ecx, 37.3, size = 8.0, col = DISTGI$norman, just = c("center", "center"))
  g_txt("Axes: estimation errors", ecx, 41.2, size = 8.0, col = DISTGI$gray, just = c("center", "center"))
  g_txt("(schematic)", ecx, 45.0, size = 8.0, col = DISTGI$gray, just = c("center", "center"))

  ## ---- Row 2, middle: cell allocation preview ------------------------------
  g_txt("Cell allocation (preview)", 80.0, 53.0, size = 8.5, col = DISTGI$ink, face = "plain")
  g_txt("Arm", 80.0, 58.4, size = 8.0, col = DISTGI$ink)
  g_math(89.8, 58.4, list(t_it("r"), t_sub("a", TRUE)), sz = 8.6, col = DISTGI$ink, align = "center")
  g_txt("Equal (%)",        95.0, 58.4, size = 8.0, col = DISTGI$ink)
  g_txt("Reuse (%)",       119.5, 58.4, size = 8.0, col = DISTGI$ink)

  arms <- c("NT", "A", "B", "C", "AB", "AC")
  rs   <- c(2, 2, 1, 1, 1, 1)
  eq_f <- rep(1 / 6, 6)
  ru_f <- sqrt(rs) / sum(sqrt(rs))
  sc   <- 54.0
  ys   <- 63.6 + (0:5) * 3.85
  for (i in seq_along(arms)) {
    g_txt(arms[i], 80.0, ys[i], size = 8.0, col = DISTGI$ink)
    g_txt(as.character(rs[i]), 89.8, ys[i], size = 8.0, col = DISTGI$ink, just = c("center", "center"))
    grid.roundrect(x = unit(95.0 + eq_f[i] * sc / 2, "mm"), y = mm_y(ys[i]),
                   width = unit(eq_f[i] * sc, "mm"), height = unit(2.35, "mm"), r = unit(0.25, "mm"),
                   gp = gpar(fill = "#CBD5E1", col = NA))
    bcol <- if (rs[i] > 1) DISTGI$norman else "#CBD5E1"
    grid.roundrect(x = unit(119.5 + ru_f[i] * sc / 2, "mm"), y = mm_y(ys[i]),
                   width = unit(ru_f[i] * sc, "mm"), height = unit(2.35, "mm"), r = unit(0.25, "mm"),
                   gp = gpar(fill = bcol, col = NA))
  }
  g_txt("16.7%", 95.0 + eq_f[1] * sc + 1.2, ys[1], size = 8.0, col = DISTGI$gray)
  g_txt("20.7%", 119.5 + ru_f[1] * sc + 1.2, ys[1], size = 8.0, col = DISTGI$norman, face = "plain")
  g_txt("14.6%", 119.5 + ru_f[3] * sc + 1.2, ys[3], size = 8.0, col = DISTGI$gray)

  for (x0 in c(95.0, 119.5)) {
    g_line(x0, 85.2, x0 + 0.22 * sc, 85.2, col = DISTGI$gray, lwd = 0.55)
    for (tv in c(0, 10, 20)) {
      tx <- x0 + (tv / 100) * sc
      g_line(tx, 85.2, tx, 86.0, col = DISTGI$gray, lwd = 0.55)
      g_txt(as.character(tv), tx, 88.7, size = 8.0, col = DISTGI$ink, just = c("center", "center"))
    }
  }

  ## ---- Row 2, right: optimal allocation preview ----------------------------
  g_txt("Optimal allocation", 143.8, 53.0, size = 8.5, col = DISTGI$ink, face = "plain")
  g_math(143.8, 64.0, list(
    t_it("n"), t_ss("a", "*", sub_it = TRUE),
    t_sp(1.3), t_prop(), t_sp(1.5),
    t_sqrt(list(t_it("r"), t_sub("a", TRUE), t_sp(1.0), t_it("w"), t_sub("a", TRUE)))
  ), sz = 9.0, col = DISTGI$ink)
  g_txt("Reuse-only baseline", 143.8, 75.0, size = 8.0, col = DISTGI$norman, face = "plain")
  g_math(143.8, 83.8, list(
    t_it("n"), t_ss("a", "reuse", sub_it = TRUE),
    t_sp(1.3), t_prop(), t_sp(1.5),
    t_sqrt(list(t_it("r"), t_sub("a", TRUE)))
  ), sz = 9.0, col = DISTGI$norman)

  ## ---- Panel b: observed four-arm example ----------------------------------
  pg_head("b", "Observed data: SNAI1 (A) + ZBTB10 (B), E2F targets (Norman)", 8.0, top = 99.5)
  ly <- 106.4
  w_obs <- txt_w("AB observed", 8.0, "plain")
  w_exp <- txt_w("Multiplicative reference", 8.0, "plain")
  sym_g <- 2.2; mid_g <- 4.2
  tot_l <- sym_g + w_obs + mid_g + sym_g + w_exp
  lx0   <- 142.8 - tot_l / 2
  grid.points(unit(lx0, "mm"), mm_y(ly), pch = 16, size = unit(2.1, "mm"),
              gp = gpar(col = DISTGI$accent, fill = DISTGI$accent))
  g_txt("AB observed", lx0 + sym_g, ly, size = 8.0, col = DISTGI$ink, face = "plain")
  lx2 <- lx0 + sym_g + w_obs + mid_g
  grid.points(unit(lx2, "mm"), mm_y(ly), pch = 18, size = unit(2.5, "mm"),
              gp = gpar(col = DISTGI$pos, fill = DISTGI$pos))
  g_txt("Multiplicative reference", lx2 + sym_g, ly, size = 8.0, col = DISTGI$ink, face = "plain")

  pg_panel(p_v, 7.5,   109.6, 99.0, 38.2)
  pg_panel(p_s, 111.5, 109.6, 62.5, 38.2)
}

dir.create(OUT_MAIN, showWarnings = FALSE, recursive = TRUE)
dir.create(OUT_SD, showWarnings = FALSE, recursive = TRUE)
set.seed(20261215)
pg_render_both(file.path(OUT_MAIN, "fig1.pdf"), file.path(OUT_MAIN, "fig1.png"), 180, H, draw_fig1)
pg_source_data(list(cells = c4[, c("arm", "score")], sd = sd_df), file.path(OUT_SD, "SourceData_Fig1.xlsx"))
cat("fig1 v2.2.0 ok\n")
