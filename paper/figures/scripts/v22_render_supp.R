## DistGI v2.2.0 Supplementary Figures S1-S4
## S1 = old Fig. S3 (calibration & power, a-f unchanged)
## S2 = old 2c->a, S2c->b, S2d->c, S1c->d (depth & guide composition)
## S3 = old 2d->a, S4c->b, S4d->c (variance interactions & mean responses)
## S4 = old S1d->a, S5a->b, S5b->c, S5c->d (sensitivity of the shared-estimation diagnostic)
source("scripts/v22_helpers.R")

dir.create(OUT_SUPP, showWarnings = FALSE, recursive = TRUE)

## ============================================================================
## FIGURE S1 | Finite-sample calibration and power (old S3a-f, same order)
## ============================================================================
draw_figS1 <- function() {
  H <- 182
  PAGE$H <- H
  marg <- read_v2("marginal") %>% filter(alpha == 0.05) %>%
    mutate(screen = factor(tools::toTitleCase(dataset), levels = c("Norman", "Replogle", "Wessels")))
  fam  <- read_v2("family_summary") %>%
    mutate(screen = factor(tools::toTitleCase(dataset), levels = c("Norman", "Replogle", "Wessels")))

  # a: Marginal power diagnostic
  pa <- ggplot(marg, aes(effect, rate, colour = screen)) +
    geom_line(linewidth = 0.65) +
    geom_point(size = 1.8) +
    scale_colour_manual(values = DS_COLS) +
    scale_x_continuous(breaks = c(-0.8, -0.4, 0, 0.4, 0.8), labels = lbl_minus) +
    scale_y_continuous(limits = c(0, 1.05), breaks = seq(0, 1, 0.2)) +
    labs(x = expression("Imposed " * italic(I)[V]), y = "Rejection at \u03b1 = 0.05") +
    theme_v22()

  # b: Deep-tail rejection under the null
  cutoffs <- c(5e-6, 2e-5, 2.15e-4, 5e-4, 1e-2, 5e-2)
  col_nms <- c("fpr_5e-06", "fpr_2e-05", "fpr_0.000215", "fpr_0.0005", "fpr_0.01", "fpr_0.05")
  db <- fam %>% filter(model == "null") %>%
    select(screen, all_of(col_nms)) %>%
    pivot_longer(all_of(col_nms), names_to = "col", values_to = "obs") %>%
    mutate(nom = cutoffs[match(col, col_nms)])
  pb <- ggplot(db, aes(nom, obs, colour = screen)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", linewidth = 0.35, colour = DISTGI$gray) +
    geom_line(linewidth = 0.65) +
    geom_point(size = 1.7) +
    scale_colour_manual(values = DS_COLS) +
    scale_x_log10(breaks = c(1e-5, 1e-4, 1e-3, 1e-2),
                  labels = trans_format("log10", math_format(10^.x))) +
    scale_y_log10(limits = c(4e-6, 0.12), breaks = c(1e-5, 1e-4, 1e-3, 1e-2, 1e-1),
                  labels = trans_format("log10", math_format(10^.x))) +
    labs(x = "Nominal threshold", y = "Observed null fraction") +
    theme_v22() +
    theme(axis.text = element_text(size = 8.6, colour = DISTGI$ink))

  # c & d: Global null FWER and mixed-family FDP
  make_fam_bar <- function(mod, ylab_txt, ymax) {
    sub <- fam %>% filter(model == mod)
    df <- bind_rows(
      tibble::tibble(screen = sub$screen, method = "BY", val = sub$BY_fdp, se = sub$BY_fdp_mcse),
      tibble::tibble(screen = sub$screen, method = "BH", val = sub$BH_fdp, se = sub$BH_fdp_mcse)
    ) %>% mutate(method = factor(method, levels = c("BY", "BH")))
    ggplot(df, aes(screen, val, fill = method)) +
      geom_hline(yintercept = 0.05, linetype = "dashed", linewidth = 0.35, colour = DISTGI$pos) +
      geom_col(position = position_dodge(width = 0.72), width = 0.66) +
      geom_errorbar(aes(ymin = pmax(0, val - se), ymax = val + se),
                    position = position_dodge(width = 0.72), width = 0.18, linewidth = 0.45, colour = DISTGI$ink) +
      scale_fill_manual(values = BY_COLS) +
      scale_y_continuous(limits = c(0, ymax), expand = expansion(mult = c(0, 0.02))) +
      labs(x = NULL, y = ylab_txt) +
      theme_v22() +
      theme(panel.grid.major.x = element_blank())
  }
  pc <- make_fam_bar("null",  "Families with any hit", 0.76)
  pd <- make_fam_bar("mixed", "Mean false discovery proportion", 0.46)

  # e: Parametric stress test
  st1 <- read_old("calibration_study")
  st2 <- read_old("_stage2/calibration_study_norman_ratio")
  de <- bind_rows(st1, st2) %>%
    filter(alpha == 0.05) %>%
    mutate(
      cfg = factor(case_when(
        grepl("^balanced", config) ~ "Balanced",
        grepl("unbal|wessels", config) ~ "Wessels",
        TRUE ~ "Scaled N."
      ), levels = c("Balanced", "Wessels", "Scaled N.")),
      dist_f = factor(case_when(
        dist == "gaussian" ~ "Normal",
        dist == "t6"       ~ "t(6)",
        TRUE               ~ "Lognormal"
      ), levels = c("Normal", "t(6)", "Lognormal")),
      x_num = as.numeric(cfg) + c(Normal = -0.18, "t(6)" = 0, Lognormal = 0.18)[as.character(dist_f)]
    )
  pe <- ggplot(de, aes(x_num, fpr, colour = dist_f)) +
    geom_hline(yintercept = 0.05, linetype = "dashed", linewidth = 0.35, colour = DISTGI$pos) +
    geom_segment(aes(x = x_num, xend = x_num, y = ci_lo, yend = ci_hi), linewidth = 0.75, lineend = "round") +
    geom_point(size = 2.1) +
    scale_colour_manual(values = c(Normal = DISTGI$norman, "t(6)" = DISTGI$replogle, Lognormal = DISTGI$wessels)) +
    scale_x_continuous(breaks = 1:3, labels = c("Balanced", "Wessels", "Scaled N."), limits = c(0.55, 3.45)) +
    scale_y_continuous(limits = c(0, 0.21), breaks = seq(0, 0.20, 0.05)) +
    labs(x = NULL, y = "Rejection at \u03b1 = 0.05") +
    theme_v22() +
    theme(panel.grid.major.x = element_blank())

  # f: Mixed-family sensitivity
  sub_m <- fam %>% filter(model == "mixed")
  df_f <- bind_rows(
    tibble::tibble(screen = sub_m$screen, method = "BY", val = sub_m$BY_power, se = sub_m$BY_power_mcse),
    tibble::tibble(screen = sub_m$screen, method = "BH", val = sub_m$BH_power, se = sub_m$BH_power_mcse)
  ) %>% mutate(method = factor(method, levels = c("BY", "BH")))
  pf <- ggplot(df_f, aes(screen, val, fill = method)) +
    geom_col(position = position_dodge(width = 0.72), width = 0.66) +
    geom_errorbar(aes(ymin = pmax(0, val - se), ymax = val + se),
                  position = position_dodge(width = 0.72), width = 0.18, linewidth = 0.45, colour = DISTGI$ink) +
    scale_fill_manual(values = BY_COLS) +
    scale_y_continuous(limits = c(0, 0.72), breaks = seq(0, 0.6, 0.2), expand = expansion(mult = c(0, 0.02))) +
    labs(x = NULL, y = "Fraction of signals selected") +
    theme_v22() +
    theme(panel.grid.major.x = element_blank())

  pg_render_both(file.path(OUT_SUPP, "figS1.pdf"), file.path(OUT_SUPP, "figS1.png"), 180, H, function() {
    PAGE$H <- H
    pg_head("a", "Marginal power diagnostic",          7.0, top = 4.5)
    pg_panel(pa,  2.5,   9.5, 84.5, 51.0)
    pg_head("b", "Deep-tail rejection under the null", 97.0, top = 4.5)
    pg_panel(pb, 92.5,   9.5, 84.5, 51.0)
    pg_head("c", "Global null",                        7.0, top = 65.5)
    pg_panel(pc,  2.5,  70.5, 84.5, 51.0)
    pg_head("d", "5% non-null records",               97.0, top = 65.5)
    pg_panel(pd, 92.5,  70.5, 84.5, 51.0)
    pg_head("e", "Parametric stress test",             7.0, top = 126.5)
    pg_panel(pe,  2.5, 131.5, 84.5, 49.0)
    pg_head("f", "Mixed-family sensitivity",          97.0, top = 126.5)
    pg_panel(pf, 92.5, 131.5, 84.5, 49.0)
  })
  cat("Fig. S1 (v2.2.0) OK\n")
}

## ============================================================================
## FIGURE S2 | Sensitivity to sequencing depth and guide composition
## ============================================================================
draw_figS2 <- function() {
  H <- 126
  PAGE$H <- H
  dp <- read_v2("depth_discoveries")
  nn <- read_v2("norman_records")
  re <- read_v2("replogle_records")
  nf <- read_v2("non_FDPS")

  # a: Norman depth comparison (old Fig. 2c) - common 130 pairs / 6,500 records
  dc <- tibble::tibble(
    cond = factor(rep(c("Original", "Subset", "Multinomial", "Hypergeom."), each = 2),
                  levels = c("Original", "Subset", "Multinomial", "Hypergeom.")),
    method = factor(rep(c("BY", "BH"), 4), levels = c("BY", "BH")),
    count = c(sum(dp$qBY_orig_full <= .05), sum(dp$qBH_orig_full <= .05),
              sum(dp$qBY_sub <= .05),       sum(dp$qBH_sub <= .05),
              sum(dp$qBY_thin <= .05),      sum(dp$qBH_thin <= .05),
              sum(dp$qBY_hyper <= .05),     sum(dp$qBH_hyper <= .05))
  )
  pa <- ggplot(dc, aes(cond, count, fill = method)) +
    geom_col(position = position_dodge(width = 0.74), width = 0.68) +
    geom_text(aes(label = count), position = position_dodge(width = 0.74),
              vjust = -0.35, size = fs(8.0), colour = DISTGI$ink) +
    scale_fill_manual(values = BY_COLS) +
    scale_y_continuous(limits = c(0, 690), breaks = c(0, 200, 400, 600), expand = expansion(mult = c(0, 0.02))) +
    labs(x = NULL, y = expression("Records at " * italic(q) * " \u2264 0.05")) +
    theme_v22() +
    theme(panel.grid.major.x = element_blank())

  # b & c: arm variance ratios and direction agreement across 20 draws (old S2c,d)
  reps <- read_v2("depth_repeats") %>%
    mutate(method_f = factor(tools::toTitleCase(method), levels = c("Multinomial", "Hypergeometric")))
  METH_COLS <- c(Multinomial = DISTGI$norman, Hypergeometric = DISTGI$replogle)

  rc <- reps %>%
    select(rep, method_f, NT, Single, Double) %>%
    pivot_longer(c(NT, Single, Double), names_to = "arm", values_to = "ratio") %>%
    mutate(arm = factor(arm, levels = c("NT", "Single", "Double")),
           x_base = as.numeric(arm) + ifelse(method_f == "Multinomial", -0.16, 0.16),
           x_jit  = x_base + ((rep - 9.5) / 19) * 0.11)
  rc_med <- rc %>% group_by(arm, method_f, x_base) %>% summarise(med = median(ratio), .groups = "drop")
  pb <- ggplot(rc, aes(x_jit, ratio, colour = method_f)) +
    geom_hline(yintercept = 1.0, linetype = "dashed", linewidth = 0.35, colour = DISTGI$gray) +
    geom_point(size = 1.4, alpha = 0.55, stroke = 0) +
    geom_segment(data = rc_med, aes(x = x_base - 0.10, xend = x_base + 0.10, y = med, yend = med),
                 colour = DISTGI$ink, linewidth = 0.85, inherit.aes = FALSE) +
    scale_colour_manual(values = METH_COLS) +
    guides(colour = guide_legend(override.aes = list(size = 2.3, alpha = 1))) +
    scale_x_continuous(breaks = 1:3, labels = c("NT", "Single", "Double"), limits = c(0.55, 3.45)) +
    scale_y_continuous(limits = c(0.98, 1.52), breaks = seq(1.0, 1.5, 0.1)) +
    labs(x = NULL, y = "Median variance ratio\n(resampled / subset)") +
    theme_v22() +
    theme(panel.grid.major.x = element_blank())

  pc <- ggplot(reps, aes(rep + 1, agreement, colour = method_f, shape = method_f)) +
    geom_line(linewidth = 0.55) +
    geom_point(size = 1.6) +
    scale_colour_manual(values = METH_COLS) +
    scale_shape_manual(values = c(Multinomial = 16, Hypergeometric = 17)) +
    scale_x_continuous(breaks = c(1, 5, 10, 15, 20)) +
    scale_y_continuous(limits = c(0.67, 0.76), breaks = seq(0.68, 0.76, 0.02)) +
    labs(x = "Draw", y = "Sign agreement with Original") +
    theme_v22()

  # d: Replogle guide concentration (old S1c)
  m_b  <- grepl("FDPSb", re$pair_id)
  m_o  <- grepl("FDPS", re$pair_id) & !m_b
  m_nf <- !grepl("FDPS", re$pair_id)
  lvls_c <- c("sgFDPSb\n(23 pairs)", "Other FDPS\n(2 pairs)",
              "Non-FDPS\n(11 pairs)", "Excl. FDPS\n(refit)")
  dd <- tibble::tibble(
    grp = factor(rep(lvls_c, each = 2), levels = lvls_c),
    adj = factor(rep(c("BY", "BH"), 4), levels = c("BY", "BH")),
    cnt = c(sum(re$q_BY[m_b]  <= .05), sum(re$q_BH[m_b]  <= .05),
            sum(re$q_BY[m_o]  <= .05), sum(re$q_BH[m_o]  <= .05),
            sum(re$q_BY[m_nf] <= .05), sum(re$q_BH[m_nf] <= .05),
            sum(nf$q_BY       <= .05), sum(nf$q_BH       <= .05))
  )
  pd <- ggplot(dd, aes(grp, cnt, fill = adj)) +
    geom_vline(xintercept = 3.5, linetype = "dashed", linewidth = 0.35, colour = DISTGI$gray) +
    geom_col(position = position_dodge(width = 0.72), width = 0.64) +
    geom_text(aes(label = cnt), position = position_dodge(width = 0.72),
              vjust = -0.35, size = fs(8.0), colour = DISTGI$ink) +
    scale_fill_manual(values = c(BY = DISTGI$replogle, BH = "#A8DEC9")) +
    scale_y_continuous(limits = c(0, 76), breaks = c(0, 20, 40, 60), expand = expansion(mult = c(0, 0.02))) +
    labs(x = NULL, y = "Selected records") +
    theme_v22() +
    theme(panel.grid.major.x = element_blank(),
          axis.text.x = element_text(size = 8.0, colour = DISTGI$ink, lineheight = 0.95))

  pg_render_both(file.path(OUT_SUPP, "figS2.pdf"), file.path(OUT_SUPP, "figS2.png"), 180, H, function() {
    PAGE$H <- H
    pg_head("a", "Norman depth comparison",            7.0, top = 4.5)
    pg_panel(pa,  2.5,  9.5, 84.5, 52.0)
    pg_head("b", "Arm variance ratios",               97.0, top = 4.5)
    pg_panel(pb, 92.5,  9.5, 84.5, 52.0)
    pg_head("c", "Direction across repeated draws",    7.0, top = 67.5)
    pg_panel(pc,  2.5, 72.5, 84.5, 52.0)
    pg_head("d", "Replogle guide concentration",      97.0, top = 67.5)
    pg_panel(pd, 92.5, 72.5, 84.5, 52.0)
  })
  cat("Fig. S2 (v2.2.0) OK\n")
}

## ============================================================================
## FIGURE S3 | Variance interactions and mean responses
## ============================================================================
draw_figS3 <- function() {
  H <- 76
  PAGE$H <- H
  nn <- read_v2("norman_records")
  sm <- read_v2("small_mean") %>% arrange(M) %>% mutate(rank = seq_len(n()))

  # a: Mean vs variance interaction (old Fig. 2d)
  dd <- nn %>%
    mutate(cat = factor(ifelse(q_BY <= .05, "BY", ifelse(q_BH <= .05, "BH only", "Other")),
                        levels = c("Other", "BH only", "BY"))) %>%
    arrange(cat)
  pa <- ggplot(dd, aes(M, V_raw, colour = cat)) +
    annotate("rect", xmin = -0.20, xmax = 0.20, ymin = -Inf, ymax = Inf, fill = DISTGI$accent_lt, alpha = 0.55) +
    geom_hline(yintercept = 0, linewidth = 0.3, colour = DISTGI$gray) +
    geom_point(aes(size = cat, alpha = cat), stroke = 0) +
    scale_colour_manual(values = c("Other" = "#C9D4DE", "BH only" = DISTGI$replogle, "BY" = DISTGI$norman)) +
    scale_size_manual(values = c("Other" = 0.75, "BH only" = 1.15, "BY" = 1.25), guide = "none") +
    scale_alpha_manual(values = c("Other" = 0.50, "BH only" = 0.85, "BY" = 0.92), guide = "none") +
    scale_x_continuous(breaks = c(-1, 0, 1, 2), labels = lbl_minus) +
    scale_y_continuous(breaks = c(-1.5, -1, -0.5, 0, 0.5, 1), labels = lbl_minus) +
    coord_cartesian(xlim = c(-1.6, 2.4), ylim = c(-1.65, 1.15)) +
    guides(colour = guide_legend(override.aes = list(size = 2.4, alpha = 1))) +
    labs(x = expression("Norman mean interaction " * italic(M)),
         y = expression("Log-variance interaction " * italic(I)[V])) +
    theme_v22() +
    theme(legend.spacing.x = unit(1.5, "mm"))

  # b: Small estimated mean interactions (old S4c)
  pb <- ggplot(sm, aes(rank, M)) +
    geom_hline(yintercept = c(-0.20, 0.20), linetype = "dashed", linewidth = 0.35, colour = DISTGI$pos) +
    geom_segment(aes(x = rank, xend = rank, y = M_lo, yend = M_hi), linewidth = 0.30, colour = "#8EB2C9") +
    geom_point(size = 0.75, colour = DISTGI$ink, stroke = 0) +
    scale_x_continuous(breaks = seq(0, 150, 50)) +
    scale_y_continuous(breaks = seq(-0.5, 0.5, 0.5), labels = lbl_minus) +
    labs(x = expression("Record rank by estimated " * italic(M)),
         y = expression(italic(M) * " (NT SD units)")) +
    theme_v22()

  # c: Single-arm mean effects (old S4d)
  pc <- ggplot(sm, aes(mean_A, mean_B)) +
    geom_hline(yintercept = 0, linewidth = 0.35, colour = DISTGI$gray) +
    geom_vline(xintercept = 0, linewidth = 0.35, colour = DISTGI$gray) +
    geom_point(size = 1.65, alpha = 0.72, colour = DISTGI$norman, stroke = 0) +
    scale_x_continuous(breaks = seq(-1.5, 1.0, 0.5), labels = lbl_minus) +
    scale_y_continuous(breaks = seq(-2.0, 1.0, 1.0), labels = lbl_minus) +
    labs(x = "A \u2212 NT (NT SD units)", y = "B \u2212 NT (NT SD units)") +
    theme_v22()

  pg_render_both(file.path(OUT_SUPP, "figS3.pdf"), file.path(OUT_SUPP, "figS3.png"), 180, H, function() {
    PAGE$H <- H
    pg_head("a", "Mean and variance interactions", 7.5, top = 4.5)
    pg_panel(pa,  2.5,  9.5, 62.0, 61.0)
    pg_head("b", "Small mean interactions",       72.3, top = 4.5)
    pg_panel(pb, 68.5,  9.5, 55.0, 61.0)
    pg_head("c", "Single-arm mean effects",      131.3, top = 4.5)
    pg_panel(pc, 127.5,  9.5, 50.0, 61.0)
  })
  cat("Fig. S3 (v2.2.0) OK\n")
}

## ============================================================================
## FIGURE S4 | Sensitivity of the shared-estimation diagnostic
## ============================================================================
draw_figS4 <- function() {
  H <- 126
  PAGE$H <- H

  # a: Partition-balanced sample splits (old S1d)
  bs <- read_v2("blocked_split") %>% filter(score == "log")
  bs$stratum <- paste0(tools::toTitleCase(bs$dataset), " ", bs$stat)
  bs$stratum <- factor(bs$stratum, levels = rev(bs$stratum))
  bs$screen  <- factor(tools::toTitleCase(bs$dataset), levels = c("Norman", "Replogle", "Wessels"))
  pa <- ggplot(bs, aes(median, stratum, colour = screen)) +
    geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.35, colour = DISTGI$gray) +
    geom_segment(aes(x = lo, xend = hi, y = stratum, yend = stratum), linewidth = 0.85, lineend = "round") +
    geom_point(size = 2.2) +
    scale_colour_manual(values = DS_COLS) +
    scale_x_continuous(limits = c(-0.58, 0.04), breaks = seq(-0.5, 0, 0.1), labels = lbl_minus) +
    labs(x = "Split \u2212 shared", y = NULL) +
    theme_v22() +
    theme(panel.grid.major.y = element_blank())

  # b & c: paired 2 x 2 capping panels (old S5a, S5b)
  cap <- read_old("_stage2/nt_counterfactual_repeats") %>%
    mutate(
      cond = factor(
        c(full = "Full", nt_capped = "NT cap", other_capped = "Non-NT", all_capped = "All cap")[condition],
        levels = c("All cap", "Non-NT", "NT cap", "Full")
      ),
      Method = factor(ifelse(kind == "coupled", "Shared", "Split"), levels = c("Shared", "Split"))
    )

  mk_cap_panel <- function(col_nm) {
    sm <- cap %>%
      group_by(cond, Method) %>%
      summarise(
        med = median(.data[[col_nm]]),
        lo  = quantile(.data[[col_nm]], 0.025),
        hi  = quantile(.data[[col_nm]], 0.975),
        .groups = "drop"
      )
    ggplot(sm, aes(med, cond, colour = Method, shape = Method)) +
      geom_vline(xintercept = 0.5, linetype = "dashed", linewidth = 0.35, colour = DISTGI$gray) +
      geom_errorbar(aes(xmin = lo, xmax = hi), width = 0, linewidth = 0.85, orientation = "y",
                    position = position_dodge(width = 0.48)) +
      geom_point(size = 2.2, position = position_dodge(width = 0.48)) +
      scale_colour_manual(values = c("Shared" = DISTGI$norman, "Split" = DISTGI$replogle)) +
      scale_shape_manual(values = c("Shared" = 16, "Split" = 15)) +
      scale_x_continuous(limits = c(0.28, 1.00), breaks = seq(0.3, 0.9, 0.2)) +
      labs(x = "Buffering fraction", y = NULL) +
      theme_v22() +
      theme(panel.grid.major.y = element_blank())
  }
  pb <- mk_cap_panel("narrow_frac")
  pc <- mk_cap_panel("wide_frac")

  # d: Paired capping interaction (old S5c)
  dif <- read_v2("paired") %>%
    filter(analysis == "gamma") %>%
    mutate(
      stratum = factor(ifelse(stat == "narrow_frac", "Narrow", "Wide"), levels = c("Wide", "Narrow")),
      lbl = fmt_minus(sprintf("%+.3f", median))
    )
  pd <- ggplot(dif, aes(median, stratum)) +
    geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.35, colour = DISTGI$gray) +
    geom_segment(aes(x = lo, xend = hi, y = stratum, yend = stratum), linewidth = 0.95, lineend = "round", colour = DISTGI$norman) +
    geom_point(size = 2.5, colour = "white", fill = DISTGI$norman, shape = 21, stroke = 0.7) +
    geom_text(aes(label = lbl), vjust = -1.1, size = fs(8.0), colour = DISTGI$ink) +
    scale_x_continuous(limits = c(-0.25, 0.05), breaks = seq(-0.2, 0.0, 0.1), labels = lbl_minus) +
    labs(x = expression(italic("\u03b3")[shared] ~ "\u2212" ~ italic("\u03b3")[split]), y = NULL) +
    theme_v22() +
    theme(panel.grid.major.y = element_blank())

  pg_render_both(file.path(OUT_SUPP, "figS4.pdf"), file.path(OUT_SUPP, "figS4.png"), 180, H, function() {
    PAGE$H <- H
    pg_head("a", "Partition-balanced sample splits",   7.0, top = 4.5)
    pg_panel(pa,  2.5,  9.5, 84.5, 52.0)
    pg_head("b", "Narrower single arms",              97.0, top = 4.5)
    pg_panel(pb, 92.5,  9.5, 84.5, 52.0)
    pg_head("c", "Wider single arms",                  7.0, top = 67.5)
    pg_panel(pc,  2.5, 72.5, 84.5, 52.0)
    pg_head("d", "Paired capping interaction",        97.0, top = 67.5)
    pg_panel(pd, 92.5, 72.5, 84.5, 52.0)
  })
  cat("Fig. S4 (v2.2.0) OK\n")
}

draw_figS1()
draw_figS2()
draw_figS3()
draw_figS4()
