## DistGI v2.0.0 Main Figures (Fig. 2, Fig. 3, Fig. 4)
## Unified R ggplot2 + plotgardener design matching Fig. 1 (theme_distgi + layout_pg)
source("scripts/R/theme_distgi.R")
source("scripts/R/layout_pg.R")
suppressMessages({
  library(ggplot2)
  library(plotgardener)
  library(dplyr)
  library(tidyr)
  library(grid)
  library(ggdist)
  library(scales)
})

DATA <- "../../results/tables_v2"
OLD  <- "../../results/tables"
OUT  <- "final"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

read_v2  <- function(nm) read.delim(file.path(DATA, paste0(nm, ".tsv")), check.names = FALSE, stringsAsFactors = FALSE)
read_old <- function(nm) read.delim(file.path(OLD,  paste0(nm, ".tsv")), check.names = FALSE, stringsAsFactors = FALSE)

## Unified publication theme: base = 9.2 -> axis.text = 8.2 pt (>=8), legend = 8.2 pt (>=8),
## ALL legends strictly top-centered above plot box (below panel title).
theme_v2 <- function(base = 9.2) {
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

## ============================================================================
## FIGURE 2 | Candidate selection, marginal calibration, depth & M-I_V
## ============================================================================
draw_fig2 <- function() {
  nn <- read_v2("norman_records")
  re <- read_v2("replogle_records")
  ws <- read_v2("wessels_records")

  # Panel a: Within-screen selection (BY / BH paired bars)
  da <- tibble::tibble(
    screen = factor(rep(c("Norman", "Replogle", "Wessels"), each = 2), levels = c("Norman", "Replogle", "Wessels")),
    method = factor(rep(c("BY", "BH"), 3), levels = c("BY", "BH")),
    count  = c(sum(nn$q_BY <= .05), sum(nn$q_BH <= .05),
               sum(re$q_BY <= .05), sum(re$q_BH <= .05),
               sum(ws$q_BY <= .05), sum(ws$q_BH <= .05))
  )
  pa <- ggplot(da, aes(screen, count, fill = method)) +
    geom_col(position = position_dodge(width = 0.72), width = 0.66) +
    geom_text(aes(label = count), position = position_dodge(width = 0.72),
              vjust = -0.35, size = fs(8.0), colour = DISTGI$ink) +
    scale_fill_manual(values = BY_COLS) +
    scale_y_continuous(limits = c(0, 690), breaks = c(0, 200, 400, 600), expand = expansion(mult = c(0, 0.02))) +
    labs(x = NULL, y = expression("Records at " * italic(q) * " ≤ 0.05")) +
    theme_v2() +
    theme(panel.grid.major.x = element_blank())

  # Panel b: Marginal null rejection (all 3 screens, alpha = 1% and 5%)
  mb <- read_v2("marginal") %>%
    filter(effect == 0) %>%
    mutate(
      screen = factor(tools::toTitleCase(dataset), levels = c("Wessels", "Replogle", "Norman")),
      alpha_lbl = factor(ifelse(alpha == 0.01, "\u03b1 = 1%", "\u03b1 = 5%"), levels = c("\u03b1 = 1%", "\u03b1 = 5%")),
      y_num = as.numeric(screen) + ifelse(alpha == 0.01, 0.14, -0.14)
    )
  pb <- ggplot(mb, aes(rate, y_num, colour = screen, shape = alpha_lbl, fill = ifelse(alpha == 0.01, "white", unname(DS_COLS[as.character(screen)])))) +
    geom_vline(xintercept = 0.01, linetype = "dotted", linewidth = 0.35, colour = DISTGI$gray) +
    geom_vline(xintercept = 0.05, linetype = "dashed", linewidth = 0.35, colour = DISTGI$gray) +
    geom_segment(aes(x = lo, xend = hi, y = y_num, yend = y_num), linewidth = 0.75, lineend = "round") +
    geom_point(size = 2.3, stroke = 0.65) +
    scale_colour_manual(values = DS_COLS, guide = "none") +
    scale_fill_identity() +
    scale_shape_manual(values = c("\u03b1 = 1%" = 22, "\u03b1 = 5%" = 21)) +
    scale_x_continuous(limits = c(0, 0.088), breaks = c(0, 0.02, 0.04, 0.06, 0.08),
                       labels = function(x) paste0(round(x * 100), "%")) +
    scale_y_continuous(breaks = 1:3, labels = c("Wessels", "Replogle", "Norman"), limits = c(0.5, 3.5)) +
    guides(shape = guide_legend(override.aes = list(colour = DISTGI$ink, fill = c("white", DISTGI$ink), size = 2.3))) +
    labs(x = "Null rejection rate", y = NULL) +
    theme_v2() +
    theme(panel.grid.major.y = element_blank())

  # Panel c: Norman depth comparison (common 130 pairs)
  dp <- read_v2("depth_discoveries")
  dc <- tibble::tibble(
    cond = factor(rep(c("Original", "Subset", "Multinomial", "Hypergeom."), each = 2),
                  levels = c("Original", "Subset", "Multinomial", "Hypergeom.")),
    method = factor(rep(c("BY", "BH"), 4), levels = c("BY", "BH")),
    count = c(sum(dp$qBY_orig_full <= .05), sum(dp$qBH_orig_full <= .05),
              sum(dp$qBY_sub <= .05),       sum(dp$qBH_sub <= .05),
              sum(dp$qBY_thin <= .05),      sum(dp$qBH_thin <= .05),
              sum(dp$qBY_hyper <= .05),     sum(dp$qBH_hyper <= .05))
  )
  pc <- ggplot(dc, aes(cond, count, fill = method)) +
    geom_col(position = position_dodge(width = 0.74), width = 0.68) +
    geom_text(aes(label = count), position = position_dodge(width = 0.74),
              vjust = -0.35, size = fs(8.0), colour = DISTGI$ink) +
    scale_fill_manual(values = BY_COLS) +
    scale_y_continuous(limits = c(0, 690), breaks = c(0, 200, 400, 600), expand = expansion(mult = c(0, 0.02))) +
    labs(x = NULL, y = expression("Records at " * italic(q) * " ≤ 0.05")) +
    theme_v2() +
    theme(panel.grid.major.x = element_blank())

  # Panel d: Mean vs variance interaction (Norman)
  dd <- nn %>%
    mutate(cat = factor(ifelse(q_BY <= .05, "BY", ifelse(q_BH <= .05, "BH", "All")),
                        levels = c("All", "BH", "BY"))) %>%
    arrange(cat)
  pd <- ggplot(dd, aes(M, V_raw, colour = cat)) +
    annotate("rect", xmin = -0.20, xmax = 0.20, ymin = -Inf, ymax = Inf, fill = DISTGI$accent_lt, alpha = 0.55) +
    geom_hline(yintercept = 0, linewidth = 0.3, colour = DISTGI$gray) +
    geom_point(aes(size = cat, alpha = cat), stroke = 0) +
    scale_colour_manual(values = c(All = "#C9D4DE", BH = DISTGI$replogle, BY = DISTGI$norman)) +
    scale_size_manual(values = c(All = 0.75, BH = 1.15, BY = 1.25), guide = "none") +
    scale_alpha_manual(values = c(All = 0.50, BH = 0.85, BY = 0.92), guide = "none") +
    scale_x_continuous(breaks = c(-1, 0, 1, 2), labels = lbl_minus) +
    scale_y_continuous(breaks = c(-1.5, -1, -0.5, 0, 0.5, 1), labels = lbl_minus) +
    coord_cartesian(xlim = c(-1.6, 2.4), ylim = c(-1.65, 1.15)) +
    guides(colour = guide_legend(override.aes = list(size = 2.4, alpha = 1))) +
    labs(x = expression("Norman mean interaction " * italic(M)),
         y = expression("Log-variance interaction " * italic(I)[V])) +
    theme_v2()

  pg_render_both(file.path(OUT, "fig2.pdf"), file.path(OUT, "fig2.png"), 180, 126, function() {
    # Row 1: top = 4.5 mm, body = 10.0 mm, height = 52.0 mm
    pg_head("a", "Within-screen selection",  7.0, top = 4.5)
    pg_panel(pa,  2.5, 9.5, 84.5, 52.0)
    pg_head("b", "Marginal null rejection", 97.0, top = 4.5)
    pg_panel(pb, 92.5, 9.5, 84.5, 52.0)
    # Row 2: top = 67.5 mm, body = 72.5 mm, height = 52.0 mm
    pg_head("c", "Norman depth comparison",  7.0, top = 67.5)
    pg_panel(pc,  2.5, 72.5, 84.5, 52.0)
    pg_head("d", "Mean and variance interactions", 97.0, top = 67.5)
    pg_panel(pd, 92.5, 72.5, 84.5, 52.0)
  })
  cat("Fig. 2 OK\n")
}

## ============================================================================
## FIGURE 3 | Shared coefficients, conditional null (halfeye!), splits & capping
## ============================================================================
draw_fig3 <- function() {
  # Panel a: Signed contrast coefficients
  mat_df <- expand.grid(
    arm = factor(c("NT", "A", "B", "AB"), levels = c("NT", "A", "B", "AB")),
    row = factor(c("I_V", "S_B", "S_A"), levels = c("I_V", "S_B", "S_A"))
  )
  mat_df$val <- c(1, -1, -1, 1,   -1, 0, 1, 0,   -1, 1, 0, 0)
  mat_df$lbl <- ifelse(mat_df$val == 1, "+1", ifelse(mat_df$val == -1, "\u22121", "0"))
  mat_df$fill_grp <- factor(mat_df$val, levels = c(-1, 0, 1))
  pa <- ggplot(mat_df, aes(arm, row, fill = fill_grp)) +
    geom_tile(colour = "white", linewidth = 1.2) +
    geom_text(aes(label = lbl, colour = val == 0), size = fs(10.0), fontface = "bold") +
    scale_fill_manual(values = c("-1" = DISTGI$norman, "0" = DISTGI$light, "1" = DISTGI$replogle), guide = "none") +
    scale_colour_manual(values = c("FALSE" = "white", "TRUE" = DISTGI$gray), guide = "none") +
    scale_y_discrete(labels = c(I_V = expression(italic(I)[V]), S_B = expression(italic(S)[B]), S_A = expression(italic(S)[A]))) +
    labs(x = NULL, y = NULL) +
    theme_v2() +
    theme(panel.grid = element_blank(), axis.line = element_blank(), axis.ticks = element_blank(),
          axis.text.x = element_text(size = 8.6, margin = margin(t = 2)),
          axis.text.y = element_text(size = 9.0, margin = margin(r = 2)))

  # Panel b: Conditional null (ggdist::stat_halfeye!) + observed diamonds
  q6 <- read_old("q6_null_shared")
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
  # Dummy legend data for top-centered legend (Null 95% vs Observed)
  leg_b <- tibble::tibble(
    val = c(NA_real_, NA_real_),
    stratum = factor(lev_order[1], levels = lev_order),
    kind = factor(c("Conditional null (95%)", "Observed"), levels = c("Conditional null (95%)", "Observed"))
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
    scale_shape_manual(values = c("Conditional null (95%)" = 16, "Observed" = 18)) +
    guides(shape = guide_legend(override.aes = list(colour = c(DISTGI$gray, DISTGI$ink), size = c(2.0, 3.0)))) +
    scale_x_continuous(limits = c(0.47, 0.96), breaks = seq(0.5, 0.9, 0.1)) +
    labs(x = "Buffering fraction", y = NULL) +
    theme_v2() +
    theme(panel.grid.major.y = element_blank())

  # Panel c: Paired change after separation
  dif <- read_v2("paired")
  dc <- dif %>%
    filter(analysis == "split") %>%
    mutate(
      stratum = factor(paste0(tools::toTitleCase(dataset), "\n", ifelse(stat == "narrow_frac", "narrow", "wide")),
                       levels = lev_order),
      screen = tools::toTitleCase(dataset),
      lbl = fmt_minus(sprintf("%+.3f", median))
    )
  pc <- ggplot(dc, aes(median, stratum, colour = screen)) +
    geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.35, colour = DISTGI$gray) +
    geom_segment(aes(x = lo, xend = hi, y = stratum, yend = stratum), linewidth = 0.95, lineend = "round") +
    geom_point(aes(fill = screen), shape = 21, colour = "white", size = 2.7, stroke = 0.65) +
    geom_text(aes(label = lbl), vjust = -0.9, size = fs(8.0), colour = DISTGI$ink) +
    scale_colour_manual(values = DS_COLS) +
    scale_fill_manual(values = DS_COLS, guide = "none") +
    scale_x_continuous(limits = c(-0.52, 0.03), breaks = seq(-0.5, 0, 0.1), labels = lbl_minus) +
    labs(x = "Split \u2212 shared", y = NULL) +
    theme_v2() +
    theme(panel.grid.major.y = element_blank())

  # Panel d: Known-truth network validation (pooled across concordant narrower & wider strata)
  tr_raw <- read_v2("TableS4_truth") %>%
    filter(scenario %in% c("zero_interaction", "buffering", "reinforcement")) %>%
    group_by(scenario) %>%
    summarise(
      Shared = sum(coupled * observed_pairs) / sum(observed_pairs),
      Split  = sum(decoupled * observed_pairs) / sum(observed_pairs),
      Oracle = mean(oracle),
      .groups = "drop"
    ) %>%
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
  # Slight vertical nudge on No interaction so Split (0.499) and Oracle (0.497) are both clearly visible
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
    geom_point(
      data = tr_long,
      aes(val, y_num, colour = method, shape = method),
      size = 2.65
    ) +
    scale_colour_manual(values = tr_cols) +
    scale_shape_manual(values = tr_shapes) +
    scale_y_continuous(breaks = 1:3, labels = levels(tr_raw$scen_lbl), limits = c(0.55, 3.45)) +
    scale_x_continuous(limits = c(0.08, 0.98), breaks = seq(0.2, 0.9, 0.2),
                       labels = function(x) sprintf("%.1f", x)) +
    labs(x = "Buffering fraction", y = NULL) +
    theme_v2() +
    theme(panel.grid.major.y = element_blank())

  pg_render_both(file.path(OUT, "fig3.pdf"), file.path(OUT, "fig3.png"), 180, 126, function() {
    pg_head("a", "Shared coefficients",            7.0, top = 4.5)
    pg_panel(pa,  2.5, 11.5, 83.0, 48.0)
    pg_head("b", "Conditional null and observed", 97.0, top = 4.5)
    pg_panel(pb, 92.5,  9.5, 85.0, 52.0)
    pg_head("c", "Paired change after splitting",  7.0, top = 67.5)
    pg_panel(pc,  2.5, 72.5, 84.5, 52.0)
    pg_head("d", "Known-truth network validation", 97.0, top = 67.5)
    pg_panel(pd, 92.5, 72.5, 85.0, 52.0)
  })
  cat("Fig. 3 OK\n")
}

## ============================================================================
## FIGURE 4 | Reuse allocation, R2 precision, regime gains & 100-rep pilot
## ============================================================================
draw_fig4 <- function() {
  alloc  <- read_v2("allocations") %>% filter(condition == "R2", strategy == "frequency")
  ew     <- read_old("allocation_effective_weights")
  replay <- read_v2("replay")
  pilot  <- read_v2("pilot_summary") %>% filter(pilot == 0.2, strategy == "pooled")

  # Panel a: Reuse and cell allocation
  da <- alloc %>%
    filter(dataset %in% c("norman", "replogle")) %>%
    inner_join(ew, by = c("dataset", "arm")) %>%
    mutate(screen = factor(tools::toTitleCase(dataset), levels = c("Norman", "Replogle"))) %>%
    arrange(screen, r)
  pa <- ggplot(da, aes(r, allocated, colour = screen, shape = screen)) +
    geom_line(linewidth = 0.65) +
    geom_point(size = 1.9, stroke = 0.3) +
    annotate("text", x = 125, y = 225, label = "Theory vs oracle\n99.55% / 98.92%",
             hjust = 1, vjust = 0, size = fs(8.0), colour = DISTGI$ink, lineheight = 1.1) +
    scale_colour_manual(values = DS_COLS[c("Norman", "Replogle")]) +
    scale_shape_manual(values = c(Norman = 16, Replogle = 17)) +
    scale_x_log10(breaks = c(1, 10, 100), labels = c("1", "10", "100")) +
    scale_y_log10(breaks = c(200, 500, 1000, 2000), labels = c("200", "500", "1,000", "2,000")) +
    labs(x = "Contrasts per arm", y = "Allocated cells") +
    theme_v2()

  # Panel b: Precision in R2 benchmark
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
    theme_v2() +
    theme(panel.grid.major.y = element_blank())

  # Panel c: Paired gains by sampling regime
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
    theme_v2() +
    theme(panel.grid.major.y = element_blank())

  # Panel d: Adaptive allocation in simulation (100 reps, mean +/- 1 MCSE)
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
    theme_v2()

  pg_render_both(file.path(OUT, "fig4.pdf"), file.path(OUT, "fig4.png"), 180, 126, function() {
    pg_head("a", "Reuse and cell allocation",        7.0, top = 4.5)
    pg_panel(pa,  2.5,  9.5, 84.5, 52.0)
    pg_head("b", "Precision in the R2 benchmark",   97.0, top = 4.5)
    pg_panel(pb, 92.5,  9.5, 84.5, 52.0)
    pg_head("c", "Paired gains by sampling regime",  7.0, top = 67.5)
    pg_panel(pc,  2.5, 72.5, 84.5, 52.0)
    pg_head("d", "Adaptive allocation in simulation", 97.0, top = 67.5)
    pg_panel(pd, 92.5, 72.5, 84.5, 52.0)
  })
  cat("Fig. 4 OK\n")
}

draw_fig2()
draw_fig3()
draw_fig4()
