## DistGI v2.2.0 Main Figures (Fig. 2 and Fig. 3)
## Fig. 2 = old Fig. 3 panels + new split-design schematic in 2a (coefficient matrix + H1/H2)
## Fig. 3 = old Fig. 4 (reuse allocation, R2 precision, regime gains, 20% pilot)
source("scripts/v22_helpers.R")

dir.create(OUT_MAIN, showWarnings = FALSE, recursive = TRUE)

## ============================================================================
## FIGURE 2 | Shared observations can inflate apparent buffering
## ============================================================================
draw_fig2 <- function() {
  H <- 122
  PAGE$H <- H

  ## --- Panel a: coefficient matrix (ggplot) ---------------------------------
  mat_df <- expand.grid(
    arm = factor(c("NT", "A", "B", "AB"), levels = c("NT", "A", "B", "AB")),
    row = factor(c("I_V", "S_B", "S_A"), levels = c("I_V", "S_B", "S_A"))
  )
  mat_df$val <- c(1, -1, -1, 1,   -1, 0, 1, 0,   -1, 1, 0, 0)
  mat_df$lbl <- ifelse(mat_df$val == 1, "+1", ifelse(mat_df$val == -1, "\u22121", "0"))
  mat_df$fill_grp <- factor(mat_df$val, levels = c(-1, 0, 1))
  pa <- ggplot(mat_df, aes(arm, row, fill = fill_grp)) +
    geom_tile(colour = "white", linewidth = 1.2) +
    geom_text(aes(label = lbl, colour = val == 0), size = fs(9.4), fontface = "bold") +
    scale_fill_manual(values = c("-1" = DISTGI$norman, "0" = DISTGI$light, "1" = DISTGI$replogle), guide = "none") +
    scale_colour_manual(values = c("FALSE" = "white", "TRUE" = DISTGI$gray), guide = "none") +
    scale_y_discrete(labels = c(I_V = expression(italic(I)[V]), S_B = expression(italic(S)[B]), S_A = expression(italic(S)[A]))) +
    labs(x = NULL, y = NULL) +
    theme_v22() +
    theme(panel.grid = element_blank(), axis.line = element_blank(), axis.ticks = element_blank(),
          axis.text.x = element_text(size = 8.6, margin = margin(t = 2)),
          axis.text.y = element_text(size = 9.2, margin = margin(r = 2)),
          plot.margin = margin(0, 0, 0, 0, unit = "mm"))

  ## --- Panel b: conditional null + observed diamonds -------------------------
  q6 <- read_any("q6_null_shared")
  lev_order <- c("Wessels\nwide", "Wessels\nnarrow", "Norman\nwide", "Norman\nnarrow")
  null_long <- q6 %>%
    filter(scheme == "null") %>%
    select(dataset, narrow_frac, wide_frac) %>%
    pivot_longer(c(narrow_frac, wide_frac), names_to = "st", values_to = "val") %>%
    mutate(
      stratum = factor(paste0(tools::toTitleCase(dataset), "\n", ifelse(st == "narrow_frac", "narrow", "wide")),
                       levels = lev_order),
      screen = tools::toTitleCase(dataset)
    )
  obs_long <- q6 %>%
    filter(scheme == "observed") %>%
    select(dataset, narrow_frac, wide_frac) %>%
    pivot_longer(c(narrow_frac, wide_frac), names_to = "st", values_to = "val") %>%
    mutate(
      stratum = factor(paste0(tools::toTitleCase(dataset), "\n", ifelse(st == "narrow_frac", "narrow", "wide")),
                       levels = lev_order),
      screen = tools::toTitleCase(dataset)
    )
  leg_b <- tibble::tibble(
    val = c(NA_real_, NA_real_),
    stratum = factor(lev_order[1], levels = lev_order),
    kind = factor(c("Null (95%)", "Observed"), levels = c("Null (95%)", "Observed"))
  )
  pb <- ggplot(null_long, aes(val, stratum)) +
    geom_vline(xintercept = 0.5, linetype = "dashed", linewidth = 0.35, colour = DISTGI$gray) +
    stat_halfeye(fill = "#A8B7C4", alpha = 0.55, slab_colour = NA,
                 interval_colour = DISTGI$gray, point_colour = DISTGI$ink,
                 .width = 0.95, point_size = 1.6, interval_size_range = c(0.65, 0.9),
                 height = 0.62, normalize = "groups") +
    geom_point(data = obs_long, aes(val, stratum, colour = screen), shape = 18, size = 3.6, inherit.aes = FALSE) +
    geom_point(data = leg_b, aes(val, stratum, shape = kind), colour = DISTGI$ink, size = 2.6, inherit.aes = FALSE, na.rm = TRUE) +
    scale_colour_manual(values = DS_COLS, guide = "none") +
    scale_shape_manual(values = c("Null (95%)" = 16, "Observed" = 18)) +
    guides(shape = guide_legend(override.aes = list(colour = c(DISTGI$gray, DISTGI$ink), size = c(2.0, 3.0)))) +
    scale_x_continuous(limits = c(0.47, 0.96), breaks = seq(0.5, 0.9, 0.1)) +
    labs(x = "Buffering fraction", y = NULL) +
    theme_v22() +
    theme(panel.grid.major.y = element_blank(),
          legend.key.size = unit(2.8, "mm"),
          legend.spacing.x = unit(1.6, "mm"))

  ## --- Panel c: paired change after splitting (+ per-split points) ----------
  dif <- read_v2("paired")
  raw <- read_v2("paired_raw")
  raw_sp <- raw %>%
    filter(analysis == "split") %>%
    mutate(
      stratum = factor(paste0(tools::toTitleCase(dataset), "\n", ifelse(stat == "narrow_frac", "narrow", "wide")),
                       levels = lev_order),
      screen = tools::toTitleCase(dataset),
      y_num = as.numeric(stratum)
    )
  dc <- dif %>%
    filter(analysis == "split") %>%
    mutate(
      stratum = factor(paste0(tools::toTitleCase(dataset), "\n", ifelse(stat == "narrow_frac", "narrow", "wide")),
                       levels = lev_order),
      screen = tools::toTitleCase(dataset),
      y_num = as.numeric(stratum),
      lbl = fmt_minus(sprintf("%+.3f", median))
    )
  pc <- ggplot() +
    geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.35, colour = DISTGI$gray) +
    geom_point(data = raw_sp, aes(difference, y_num, colour = screen),
               position = position_jitter(width = 0, height = 0.11, seed = 20261217),
               size = 0.55, alpha = 0.25, stroke = 0, shape = 16) +
    geom_segment(data = dc, aes(x = lo, xend = hi, y = y_num, yend = y_num, colour = screen),
                 linewidth = 0.95, lineend = "round") +
    geom_point(data = dc, aes(median, y_num, fill = screen), shape = 21, colour = "white", size = 2.45, stroke = 0.6) +
    geom_text(data = dc, aes(median, y_num, label = lbl), vjust = -0.88, size = fs(8.0), colour = DISTGI$ink) +
    scale_colour_manual(values = DS_COLS) +
    scale_fill_manual(values = DS_COLS, guide = "none") +
    guides(colour = guide_legend(override.aes = list(size = 2.2, alpha = 1))) +
    scale_x_continuous(limits = c(-0.54, 0.06), breaks = c(-0.4, -0.2, 0.0), labels = lbl_minus) +
    scale_y_continuous(breaks = 1:4, labels = levels(dc$stratum), limits = c(0.45, 4.78)) +
    coord_cartesian(clip = "off") +
    labs(x = "Split \u2212 shared", y = NULL) +
    theme_v22() +
    theme(panel.grid.major.y = element_blank(),
          legend.key.size = unit(2.8, "mm"),
          legend.spacing.x = unit(1.6, "mm"))

  ## --- Panel d: known-truth network validation ------------------------------
  tr_raw <- read_v2("TableS4_truth") %>%
    filter(scenario %in% c("zero_interaction", "buffering", "reinforcement"),
           stratum == "pooled") %>%
    transmute(scenario, Shared = shared, Split = split, Oracle = oracle) %>%
    mutate(
      scen_lbl = factor(
        c(zero_interaction = "No\ninteraction",
          buffering        = "True\nbuffering",
          reinforcement    = "True\nreinforcement")[scenario],
        levels = c("True\nreinforcement", "True\nbuffering", "No\ninteraction")
      )
    )
  tr_long <- tr_raw %>%
    pivot_longer(c(Shared, Split, Oracle), names_to = "method", values_to = "val") %>%
    mutate(method = factor(method, levels = c("Shared", "Split", "Oracle")))
  tr_cols   <- c("Shared" = DISTGI$norman, "Split" = DISTGI$replogle, "Oracle" = DISTGI$wessels)
  tr_shapes <- c("Shared" = 16, "Split" = 15, "Oracle" = 18)
  tr_long <- tr_long %>%
    mutate(y_num = as.numeric(scen_lbl) + ifelse(scenario == "zero_interaction" & method == "Oracle", -0.22, 0))

  pd <- ggplot() +
    geom_vline(xintercept = 0.5, linetype = "dashed", linewidth = 0.35, colour = DISTGI$gray) +
    geom_segment(
      data = tr_raw,
      aes(x = Shared - 0.025, xend = Split + 0.028, y = as.numeric(scen_lbl), yend = as.numeric(scen_lbl)),
      colour = DISTGI$gray, linewidth = 0.65,
      arrow = arrow(length = unit(1.5, "mm"), type = "closed")
    ) +
    geom_point(data = tr_long, aes(val, y_num, colour = method, shape = method), size = 2.5) +
    scale_colour_manual(values = tr_cols) +
    scale_shape_manual(values = tr_shapes) +
    scale_y_continuous(breaks = 1:3, labels = levels(tr_raw$scen_lbl), limits = c(0.55, 3.45)) +
    scale_x_continuous(limits = c(0.08, 0.98), breaks = seq(0.2, 0.9, 0.2),
                       labels = function(x) sprintf("%.1f", x)) +
    labs(x = "Buffering fraction", y = NULL) +
    theme_v22() +
    theme(panel.grid.major.y = element_blank(),
          legend.key.size = unit(2.6, "mm"),
          legend.spacing.x = unit(1.2, "mm"))

  pg_render_both(file.path(OUT_MAIN, "fig2.pdf"), file.path(OUT_MAIN, "fig2.png"), 180, H, function() {
    PAGE$H <- H
    pg_head("a", "Shared coefficients and split design", 8.0, top = 4.5)
    pg_panel(pa, 4.0, 10.8, 40.5, 38.5)

    ## Split-design schematic (right of the matrix): H1/H2 labels keep the two
    ## disjoint halves distinct from perturbation arms A and B.
    g_txt("Each unique arm is split once per replicate;", 48.0, 12.4, size = 8.0, col = DISTGI$ink)
    g_txt("the same split is used across the network; H1, H2: disjoint halves.", 48.0, 16.2, size = 8.0, col = DISTGI$ink)

    ## Column headers
    g_txt("Single-arm direction", 95.0, 22.4, size = 8.2, col = DISTGI$ink, just = c("center", "center"))
    g_math(95.0, 27.0, list(t_it("S"), t_sub("A", TRUE), t_rm(", "), t_it("S"), t_sub("B", TRUE)),
           sz = 8.8, col = DISTGI$ink, align = "center")
    g_txt("Four-arm interaction", 147.0, 22.4, size = 8.2, col = DISTGI$ink, just = c("center", "center"))
    g_math(147.0, 27.0, list(t_it("I"), t_sub("V")), sz = 8.8, col = DISTGI$ink, align = "center")

    ## Row labels
    g_txt("Shared", 48.0, 32.4, size = 8.4, col = DISTGI$ink, just = c("left", "center"))
    g_txt("Split",  48.0, 40.4, size = 8.4, col = DISTGI$ink, just = c("left", "center"))

    ## H1/H2 cells
    h1_fill <- "#E5F2F8"; h1_col <- DISTGI$norman
    h2_fill <- "#D8F2ED"; h2_col <- DISTGI$replogle
    cell <- function(cx, cy, lab, fill, col) {
      g_rrect(cx - 15.0, cy - 2.9, 30.0, 5.8, fill = fill, col = col, lwd = 0.9, r = 1.5)
      g_txt(lab, cx, cy, size = 8.8, col = col, face = "bold", just = c("center", "center"))
    }
    cell(95.0, 32.4, "H1", h1_fill, h1_col)
    cell(147.0, 32.4, "H1", h1_fill, h1_col)
    cell(95.0, 40.4, "H1", h1_fill, h1_col)
    cell(147.0, 40.4, "H2", h2_fill, h2_col)

    ## Bottom brackets and notes
    g_bracket(80.0, 110.0, 44.2, depth = 1.5, col = DISTGI$gray, lwd = 0.7)
    g_bracket(132.0, 162.0, 44.2, depth = 1.5, col = DISTGI$gray, lwd = 0.7)
    g_txt("identical grouping in both rows", 95.0, 48.9, size = 8.0, col = DISTGI$gray, just = c("center", "center"))
    g_txt("equal sample size in both rows", 147.0, 48.9, size = 8.0, col = DISTGI$gray, just = c("center", "center"))

    ## Lower row: 2b, 2c, 2d
    pg_head("b", "Conditional null and observed",  7.5, top = 60.0)
    pg_panel(pb,  2.0,  65.5, 57.5, 54.0)
    pg_head("c", "Paired change after splitting", 65.5, top = 60.0)
    pg_panel(pc, 60.5,  65.5, 57.5, 54.0)
    pg_head("d", "Known-truth validation",        124.5, top = 60.0)
    pg_panel(pd, 119.5,  65.5, 58.0, 54.0)
  })
  cat("Fig. 2 (v2.2.0) OK\n")
}

## ============================================================================
## FIGURE 3 | Reuse-based allocation and estimation precision (old Fig. 4)
## ============================================================================
draw_fig3 <- function() {
  H <- 126
  PAGE$H <- H
  alloc  <- read_v2("allocations") %>% filter(condition == "R2", strategy == "frequency")
  ew     <- read_old("allocation_effective_weights")
  replay <- read_v2("replay")
  pilot  <- read_v2("pilot_summary") %>% filter(pilot == 0.2, strategy == "pooled")

  ## Panel a: Reuse and cell allocation (Norman 60,000; Replogle 20,000 cells)
  da <- alloc %>%
    filter(dataset %in% c("norman", "replogle")) %>%
    inner_join(ew, by = c("dataset", "arm")) %>%
    mutate(screen = factor(ifelse(dataset == "norman", "Norman (60k)", "Replogle (20k)"),
                           levels = c("Norman (60k)", "Replogle (20k)"))) %>%
    arrange(screen, r)
  pa <- ggplot(da, aes(r, allocated, colour = screen, shape = screen)) +
    geom_line(linewidth = 0.65) +
    geom_point(size = 1.9, stroke = 0.3) +
    annotate("text", x = 125, y = 222, label = "First-order efficiency vs oracle\n99.55% / 98.92%",
             hjust = 1, vjust = 0, size = fs(8.0), colour = DISTGI$ink, lineheight = 1.1) +
    scale_colour_manual(values = c("Norman (60k)" = DISTGI$norman, "Replogle (20k)" = DISTGI$replogle)) +
    scale_shape_manual(values = c("Norman (60k)" = 16, "Replogle (20k)" = 17)) +
    scale_x_log10(breaks = c(1, 10, 100), labels = c("1", "10", "100")) +
    scale_y_log10(breaks = c(200, 500, 1000, 2000), labels = c("200", "500", "1,000", "2,000")) +
    labs(x = "Contrasts per arm", y = "Allocated cells") +
    theme_v22()

  ## Panel b: Precision in the R2 benchmark
  str_lvls <- c("Empirical\noracle", "Reuse", "Uniform", "Abundance")
  str_map  <- c(empirical_oracle = "Empirical\noracle", frequency = "Reuse", uniform = "Uniform", original = "Abundance")
  db <- replay %>%
    filter(dataset %in% c("norman", "replogle"), condition == "R2") %>%
    select(dataset, original, uniform, frequency, empirical_oracle) %>%
    pivot_longer(-dataset, names_to = "strat", values_to = "rmse") %>%
    group_by(dataset, strat) %>%
    summarise(med = median(rmse), lo = quantile(rmse, 0.025), hi = quantile(rmse, 0.975), .groups = "drop") %>%
    mutate(
      screen = factor(tools::toTitleCase(dataset), levels = c("Norman", "Replogle")),
      strat_f = factor(str_map[strat], levels = str_lvls),
      y_num = as.numeric(strat_f) + ifelse(dataset == "norman", 0.13, -0.13)
    )
  pb <- ggplot(db, aes(med, y_num, colour = screen, shape = screen)) +
    geom_segment(aes(x = lo, xend = hi, y = y_num, yend = y_num), linewidth = 0.85, lineend = "round") +
    geom_point(size = 2.3) +
    scale_colour_manual(values = DS_COLS[c("Norman", "Replogle")]) +
    scale_shape_manual(values = c(Norman = 16, Replogle = 17)) +
    scale_x_continuous(limits = c(0.13, 0.385), breaks = seq(0.15, 0.35, 0.05)) +
    scale_y_continuous(breaks = 1:4, labels = str_lvls, limits = c(0.5, 4.5)) +
    labs(x = "RMSE relative to full library", y = NULL) +
    theme_v22() +
    theme(panel.grid.major.y = element_blank())

  ## Panel c: Paired gains by sampling regime
  dc <- replay %>%
    filter(dataset %in% c("norman", "replogle"), condition %in% c("R0", "R1", "R2")) %>%
    group_by(dataset, condition) %>%
    summarise(med = median(gain_vs_original) * 100,
              lo  = quantile(gain_vs_original, 0.025) * 100,
              hi  = quantile(gain_vs_original, 0.975) * 100, .groups = "drop") %>%
    mutate(
      screen = factor(tools::toTitleCase(dataset), levels = c("Norman", "Replogle")),
      cond_f = factor(condition, levels = c("R0", "R1", "R2")),
      y_num  = as.numeric(cond_f) + ifelse(dataset == "norman", 0.13, -0.13)
    )
  pc <- ggplot(dc, aes(med, y_num, colour = screen, shape = screen)) +
    geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.35, colour = DISTGI$gray) +
    geom_segment(aes(x = lo, xend = hi, y = y_num, yend = y_num), linewidth = 0.85, lineend = "round") +
    geom_point(size = 2.3) +
    scale_colour_manual(values = DS_COLS[c("Norman", "Replogle")]) +
    scale_shape_manual(values = c(Norman = 16, Replogle = 17)) +
    scale_x_continuous(limits = c(-2, 62), breaks = seq(0, 60, 10)) +
    scale_y_continuous(breaks = 1:3, labels = c("R0", "R1", "R2"), limits = c(0.5, 3.5)) +
    labs(x = "RMSE reduction vs abundance (%)", y = NULL) +
    theme_v22() +
    theme(panel.grid.major.y = element_blank())

  ## Panel d: Adaptive allocation in simulation (100 reps, mean +/- 1 MCSE)
  dd <- pilot %>%
    mutate(screen = factor(tools::toTitleCase(dataset), levels = c("Norman", "Replogle"))) %>%
    arrange(screen, D)
  pd <- ggplot(dd, aes(D, ratio, colour = screen, shape = screen)) +
    geom_hline(yintercept = 1.0, linetype = "dashed", linewidth = 0.35, colour = DISTGI$gray) +
    geom_line(linewidth = 0.65) +
    geom_errorbar(aes(ymin = ratio - mcse, ymax = ratio + mcse), width = 0.0022, linewidth = 0.5) +
    geom_point(size = 2.1) +
    scale_colour_manual(values = DS_COLS[c("Norman", "Replogle")]) +
    scale_shape_manual(values = c(Norman = 16, Replogle = 17)) +
    scale_x_continuous(breaks = seq(0, 0.08, 0.02)) +
    scale_y_continuous(breaks = seq(0.96, 1.00, 0.01)) +
    labs(x = expression("Realised weight heterogeneity " * italic(D)), y = "Pooled / reuse RMSE") +
    theme_v22()

  pg_render_both(file.path(OUT_MAIN, "fig3.pdf"), file.path(OUT_MAIN, "fig3.png"), 180, H, function() {
    PAGE$H <- H
    pg_head("a", "Reuse and cell allocation",        7.0, top = 4.5)
    pg_panel(pa,  2.5,  9.5, 84.5, 52.0)
    pg_head("b", "Precision in the R2 benchmark",   97.0, top = 4.5)
    pg_panel(pb, 92.5,  9.5, 84.5, 52.0)
    pg_head("c", "Paired gains by sampling regime",  7.0, top = 67.5)
    pg_panel(pc,  2.5, 72.5, 84.5, 52.0)
    pg_head("d", "Adaptive allocation in simulation", 97.0, top = 67.5)
    pg_panel(pd, 92.5, 72.5, 84.5, 52.0)
  })
  cat("Fig. 3 (v2.2.0) OK\n")
}

draw_fig2()
draw_fig3()
