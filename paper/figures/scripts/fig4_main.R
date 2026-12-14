## Fig. 4 | Network-aware cell allocation under fixed budgets (180 x 132 mm, 2 x 2 grid)
source("scripts/R/theme_distgi.R"); source("scripts/R/data_loaders.R"); source("scripts/R/layout_pg.R")
suppressMessages({library(grid); library(ggplot2); library(plotgardener); library(dplyr); library(tidyr)})
th <- theme_distgi(base = 9.5)

## ---- a Arm reuse (frozen table: allocation_effective_weights.tsv) ----------
ew <- read_tbl("allocation_effective_weights.tsv")
ew$dataset <- factor(ew$dataset, levels = c("norman", "replogle"))
ew <- ew %>% group_by(dataset) %>% arrange(desc(r), arm) %>% mutate(rank = row_number()) %>% ungroup()
nt_r <- ew %>% filter(arm == "NT") %>% select(dataset, r)

pa <- ggplot(ew, aes(rank, r, colour = dataset)) +
  geom_hline(yintercept = 1, linewidth = .25, linetype = "22", colour = DISTGI$gray) +
  geom_line(linewidth = .4, alpha = .55) +
  geom_point(aes(shape = dataset), size = 1.0) +
  geom_text(data = nt_r, aes(x = ifelse(dataset == "norman", 14, 14),
                             y = ifelse(dataset == "norman", 125, 34),
                             label = sprintf("NT %d", r), colour = dataset),
            hjust = 0, vjust = .5, size = fs(8.2), fontface = "bold", show.legend = FALSE) +
  scale_y_log10(breaks = c(1, 3, 10, 30, 100), limits = c(.8, 220)) +
  scale_shape_manual(values = c(norman = 16, replogle = 17),
                     labels = c(norman = "Norman (CRISPRa)", replogle = "Replogle (CRISPRi)")) +
  scale_colour_manual(values = c(norman = DISTGI$norman, replogle = DISTGI$replogle),
                      labels = c(norman = "Norman (CRISPRa)", replogle = "Replogle (CRISPRi)")) +
  labs(x = "arm rank (by reuse)", y = expression("arm reuse count " * italic(r)[italic(a)] * " (log)")) +
  guides(colour = guide_legend(override.aes = list(size = 2.0, linewidth = 0.5)),
         shape  = guide_legend(override.aes = list(size = 2.0))) +
  th + theme(legend.position = "top", legend.justification = "center",
             legend.margin = margin(0, 0, 0.4, 0, "mm"), legend.box.margin = margin(-1.2, 0, -0.4, 0, "mm"),
             legend.text = element_text(size = 8.0),
             plot.margin = margin(1, 2, 1, 1, "mm"))

## ---- b Weight-estimation cost & theoretical efficiency (merges old Fig. S3) -
h <- read_tbl("allocation_hetero_summary.tsv")
h$dataset <- factor(h$dataset, levels = c("norman", "replogle"))
th_tbl <- read_tbl("allocation_efficiency_theory.tsv")
th_tbl$dataset <- factor(th_tbl$dataset, levels = c("norman", "replogle"))
Dg <- seq(0, .112, length.out = 160)

# Cost curve data (Norman & Replogle naive plug-in from the exact same frozen table)
h_plug <- h %>% select(dataset, scenario, D_mean, ratio = rel_plugin, lo = rel_lo_plugin, hi = rel_hi_plugin)
h_ora  <- h %>% select(dataset, scenario, D_mean, ratio = rel_asym_oracle, lo = rel_lo_asym_oracle, hi = rel_hi_asym_oracle)

y_top <- max(h_plug$ratio, na.rm = TRUE) + 0.025
y_bot <- min(h_ora$ratio, 1 / sqrt(1 + max(Dg)), na.rm = TRUE) - 0.022

pb <- ggplot(data.frame(D = Dg), aes(D, 1 / sqrt(1 + D))) +
  geom_hline(yintercept = 1, linetype = "22", linewidth = .35, colour = DISTGI$gray) +
  # Naive plug-in cost curve (old Fig. S3; Norman solid coral, Replogle dashed coral)
  geom_line(data = h_plug, aes(D_mean, ratio, linetype = dataset), colour = DISTGI$pos,
            linewidth = .5, inherit.aes = FALSE) +
  geom_point(data = h_plug, aes(D_mean, ratio, shape = dataset), colour = DISTGI$pos,
             size = 1.5, inherit.aes = FALSE) +
  # Analytic first-order efficiency curve 1 / sqrt(1 + D)
  geom_line(linewidth = .55, colour = DISTGI$ink) +
  # Simulated Oracle points (colored by dataset, matching top legend)
  geom_point(data = h_ora, aes(D_mean, ratio, colour = dataset, shape = dataset),
             size = 1.5, alpha = .9, inherit.aes = FALSE) +
  # Two real-network diamonds (cv2, theory_efficiency_rmse)
  geom_point(data = th_tbl, aes(cv2, theory_efficiency_rmse, fill = dataset),
             shape = 23, size = 2.3, colour = DISTGI$ink, stroke = .4, inherit.aes = FALSE) +
  # Clean direct labels (>= 8 pt, zero overlap; split theoretical curve vs simulated oracle)
  annotate("text", x = 0.052, y = 1.124, label = "naive plug-in", size = fs(8.0),
           colour = DISTGI$pos, fontface = "bold", hjust = 0.5) +
  annotate("text", x = 0.110, y = 1.012, label = "reuse (1.0)", size = fs(8.0),
           colour = DISTGI$gray, hjust = 1) +
  annotate("text", x = 0.000, y = 0.936, label = "First-order prediction (line)", size = fs(8.0),
           colour = DISTGI$ink, hjust = 0) +
  annotate("text", x = 0.000, y = 0.955, label = "Simulated oracle (points)", size = fs(8.0),
           colour = DISTGI$ink, hjust = 0) +
  annotate("segment", x = th_tbl$cv2[1], xend = 0.012, y = th_tbl$theory_efficiency_rmse[1] + 0.004,
           yend = 1.038, linewidth = .25, colour = DISTGI$norman) +
  annotate("text", x = 0.012, y = 1.044, label = sprintf("%.4f", th_tbl$cv2[1]),
           size = fs(8.0), colour = DISTGI$norman, hjust = 0.35, vjust = 0) +
  annotate("segment", x = th_tbl$cv2[2], xend = 0.036, y = th_tbl$theory_efficiency_rmse[2] + 0.004,
           yend = 1.028, linewidth = .25, colour = DISTGI$replogle) +
  annotate("text", x = 0.037, y = 1.033, label = sprintf("%.4f", th_tbl$cv2[2]),
           size = fs(8.0), colour = DISTGI$replogle, hjust = 0, vjust = 0) +
  scale_colour_manual(values = c(norman = DISTGI$norman, replogle = DISTGI$replogle)) +
  scale_fill_manual(values = c(norman = DISTGI$norman, replogle = DISTGI$replogle)) +
  scale_shape_manual(values = c(norman = 16, replogle = 17)) +
  scale_linetype_manual(values = c(norman = "solid", replogle = "22")) +
  scale_x_continuous(breaks = c(0, .05, .10), labels = c("0", "0.05", "0.10")) +
  scale_y_continuous(breaks = c(.95, 1.00, 1.05, 1.10)) +
  coord_cartesian(xlim = c(-0.002, 0.114), ylim = c(y_bot, y_top)) +
  labs(x = expression("realised heterogeneity " * bar(italic(D))), y = "RMSE ratio to reuse") +
  th + theme(legend.position = "none")

## ---- c Two-stage pilot (4 distinct rows; pooled & direct reuse coincide) ----
raw <- read_tbl("allocation_two_stage_raw.tsv")
raw <- raw[raw$scenario == "very_high", ]
stopifnot(nrow(raw) > 0)
base <- raw %>% filter(strategy == "pooled_reuse") %>% select(dataset, rep, base = rmse)
rd <- raw %>% inner_join(base, by = c("dataset", "rep")) %>% mutate(rel = rmse / base)
keep <- c(asym_oracle = "oracle", pooled_plugin = "pooled plug-in",
          pooled_shrinkage = "pooled shrinkage",
          pooled_reuse = "reuse allocation", direct_reuse = "direct reuse",
          separate_plugin = "separate plug-in")
rd <- rd %>% filter(strategy %in% names(keep)) %>%
  mutate(strategy_full = keep[strategy])
# Verify pooled_reuse and direct_reuse are strictly identical across all 40 dataset x rep pairs
chk_pr <- rd %>% filter(strategy == "pooled_reuse") %>% arrange(dataset, rep)
chk_dr <- rd %>% filter(strategy == "direct_reuse") %>% arrange(dataset, rep)
stopifnot(nrow(chk_pr) == 40, max(abs(chk_pr$rmse - chk_dr$rmse)) < 1e-12)
plot_lvls <- c("separate plug-in", "reuse allocation", "pooled shrinkage", "pooled plug-in")
ds <- rd %>% filter(!strategy %in% c("direct_reuse", "asym_oracle")) %>%
  mutate(strategy = factor(strategy_full, levels = plot_lvls)) %>%
  group_by(strategy, dataset) %>%
  summarise(m = mean(rel), lo = quantile(rel, .025), hi = quantile(rel, .975), .groups = "drop")
ts_sum <- read_tbl("allocation_two_stage_summary.tsv")
ts_sum <- ts_sum[ts_sum$scenario == "very_high", ]
ds$dataset <- factor(tools::toTitleCase(as.character(ds$dataset)), levels = c("Norman", "Replogle"))

pc <- ggplot(ds, aes(m, strategy, colour = dataset, shape = dataset)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = 1.5, ymax = 2.5, fill = DISTGI$light, alpha = .65) +
  geom_vline(xintercept = 1, linetype = "22", linewidth = .3, colour = DISTGI$gray) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = .45,
                 position = position_dodge(width = .46)) +
  geom_point(position = position_dodge(width = .46), size = 1.8) +
  scale_colour_manual(values = c(Norman = DISTGI$norman, Replogle = DISTGI$replogle)) +
  scale_shape_manual(values = c(Norman = 16, Replogle = 17)) +
  scale_x_continuous(breaks = c(.95, 1.00, 1.05, 1.10)) +
  coord_cartesian(xlim = c(.92, 1.12)) +
  labs(x = "RMSE relative to reuse", y = NULL) +
  th + theme(legend.position = "top", legend.justification = "center",
             legend.margin = margin(0, 0, 0.4, 0, "mm"), legend.box.margin = margin(-1.2, 0, -0.4, 0, "mm"),
             legend.text = element_text(size = 8.0), panel.grid.major.y = element_blank(),
             plot.margin = margin(1, 2, 1, 1, "mm"))

## ---- d Empirical resampling on real libraries (descriptive labels + Win rate)
rp <- read_tbl("replay_r012_paired.tsv")
rp <- rp[rp$condition %in% c("R0", "R1", "R2"), ]
rp$dataset <- factor(tools::toTitleCase(rp$dataset), levels = c("Norman", "Replogle"))
reg_labs <- c(R0 = "Without repl.\n(finite)", R1 = "With repl.\n(capped)", R2 = "With repl.\n(uncapped)")
rp$regime <- factor(reg_labs[rp$condition], levels = unname(reg_labs))
wr <- rp %>% mutate(win = win * 100, xlab = ifelse(dataset == "Norman", 78, 109))

pd <- ggplot(rp, aes(red_median * 100, regime, colour = dataset, shape = dataset)) +
  geom_vline(xintercept = 0, linewidth = .3, colour = DISTGI$gray) +
  geom_errorbarh(aes(xmin = lo * 100, xmax = hi * 100), height = 0, linewidth = .45,
                 position = position_dodge(width = .46)) +
  geom_point(size = 1.7, position = position_dodge(width = .46)) +
  annotate("text", x = 93.5, y = 3.74, label = "Win rate", colour = DISTGI$ink,
           size = fs(8.0), fontface = "bold", hjust = 0.5) +
  annotate("text", x = 78, y = 3.40, label = "Norman", colour = DISTGI$norman,
           size = fs(8.0), fontface = "bold", hjust = 0.5) +
  annotate("text", x = 109, y = 3.40, label = "Replogle", colour = DISTGI$replogle,
           size = fs(8.0), fontface = "bold", hjust = 0.5) +
  geom_text(data = wr, aes(x = xlab, y = regime, label = sprintf("%.0f%%", win), colour = dataset),
            hjust = 0.5, vjust = 0.5, size = fs(8.0), show.legend = FALSE, inherit.aes = FALSE) +
  scale_colour_manual(values = c(Norman = DISTGI$norman, Replogle = DISTGI$replogle)) +
  scale_shape_manual(values = c(Norman = 16, Replogle = 17)) +
  scale_x_continuous(breaks = c(0, 20, 40, 60)) +
  coord_cartesian(xlim = c(-10, 122), ylim = c(0.55, 3.82), clip = "off") +
  labs(x = "paired RMSE reduction (%)", y = NULL) +
  th + theme(legend.position = "none", panel.grid.major.y = element_blank(),
             axis.text.y = element_text(lineheight = 0.92))

## ---- Centered panel-b legend (below panel title, above plot box) -----------
H4 <- 119
draw_pb_legend <- function(cx = 138.0, y_top = 11.4) {
  gp_txt <- gpar(fontfamily = "Arial", fontsize = 8.0, fontface = "plain", col = DISTGI$ink)
  w1 <- convertWidth(grobWidth(textGrob("Norman (solid)",    gp = gp_txt)), "mm", valueOnly = TRUE)
  w2 <- convertWidth(grobWidth(textGrob("Replogle (dashed)", gp = gp_txt)), "mm", valueOnly = TRUE)
  sym_w <- 2.4; sym_gap <- 1.4; mid_gap <- 5.0
  tot <- sym_w + sym_gap + w1 + mid_gap + sym_w + sym_gap + w2
  x0 <- cx - tot / 2
  y_grid <- unit(H4 - y_top, "mm")
  grid.points(unit(x0 + sym_w / 2, "mm"), y_grid, pch = 16, size = unit(2.0, "mm"),
              gp = gpar(col = DISTGI$norman, fill = DISTGI$norman))
  grid.text("Norman (solid)", x = unit(x0 + sym_w + sym_gap, "mm"), y = y_grid,
            just = c("left", "center"), gp = gp_txt)
  x2 <- x0 + sym_w + sym_gap + w1 + mid_gap
  grid.points(unit(x2 + sym_w / 2, "mm"), y_grid, pch = 17, size = unit(2.0, "mm"),
              gp = gpar(col = DISTGI$replogle, fill = DISTGI$replogle))
  grid.text("Replogle (dashed)", x = unit(x2 + sym_w + sym_gap, "mm"), y = y_grid,
            just = c("left", "center"), gp = gp_txt)
}

draw_fig4 <- function() {
  # Strict 2x2 grid with 4.5 mm clear white gutter before b & d (letters strictly aligned at x = 90.0)
  pg_head("a", "Arm reuse", 8.0, top = 4.0)
  pg_panel(pa,  6.5,  8.4, 79.0, 49.0)
  pg_head("b", "Weight-estimation cost and efficiency", 95.2, top = 4.0)
  draw_pb_legend(cx = 138.0, y_top = 11.4)
  pg_panel(pb, 93.0, 14.8, 83.5, 42.6)
  pg_head("c", "Two-stage pilot", 8.0, top = 62.0)
  pg_panel(pc,  6.5, 66.4, 79.0, 49.5)
  pg_head("d", "Empirical resampling", 95.2, top = 62.0)
  pg_panel(pd, 92.5, 73.6, 84.5, 42.3)
}

pg_render_both("final/fig4.pdf", "final/fig4.png", 180, H4, draw_fig4)
replay_per_rep <- read_tbl("replay_r012_raw.tsv")
cost_curve <- h %>% select(dataset, scenario, D_mean, rel_asym_oracle, rel_lo_asym_oracle, rel_hi_asym_oracle,
                           rel_plugin, rel_lo_plugin, rel_hi_plugin)
pg_source_data(list(reuse = ew, hetero = h, cost_curve = cost_curve, theory = th_tbl,
                    two_stage = rd, two_stage_summary = ts_sum, replay = rp, replay_per_rep = replay_per_rep),
               "../source_data/SourceData_Fig4.xlsx")
cat("fig4 ok\n")
