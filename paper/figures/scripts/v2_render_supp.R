## DistGI v2.0.0 Supplementary Figures S1-S5
## Unified R ggplot2 + plotgardener design matching Fig. 1–4
source("scripts/R/theme_distgi.R")
source("scripts/R/layout_pg.R")
suppressMessages({
  library(ggplot2)
  library(plotgardener)
  library(dplyr)
  library(tidyr)
  library(grid)
  library(scales)
})

DATA <- "../../results/tables_v2"
OLD  <- "../../results/tables"
OUT  <- "supplementary"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

read_v2  <- function(nm) read.delim(file.path(DATA, paste0(nm, ".tsv")), check.names = FALSE, stringsAsFactors = FALSE)
read_old <- function(nm) read.delim(file.path(OLD,  paste0(nm, ".tsv")), check.names = FALSE, stringsAsFactors = FALSE)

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
## FIGURE S1 | Technical partition sensitivity & FDPS representation
## ============================================================================
draw_figS1 <- function() {
  nn <- read_v2("norman_records")
  re <- read_v2("replogle_records")
  ws <- read_v2("wessels_records")

  # a: Within-partition resampling (Pooled vs Stratified BY counts)
  da <- tibble::tibble(
    screen = factor(rep(c("Norman", "Replogle", "Wessels"), each = 2), levels = c("Norman", "Replogle", "Wessels")),
    scheme = factor(rep(c("Pooled", "Stratified"), 3), levels = c("Pooled", "Stratified")),
    count  = c(sum(nn$q_BY <= .05), sum(nn$q_BY_stratified <= .05),
               sum(re$q_BY <= .05), sum(re$q_BY_stratified <= .05),
               sum(ws$q_BY <= .05), sum(ws$q_BY_stratified <= .05))
  )
  pa <- ggplot(da, aes(screen, count, fill = scheme)) +
    geom_col(position = position_dodge(width = 0.72), width = 0.66) +
    geom_text(aes(label = count), position = position_dodge(width = 0.72),
              vjust = -0.35, size = fs(8.0), colour = DISTGI$ink) +
    scale_fill_manual(values = c(Pooled = DISTGI$norman, Stratified = "#B3D0E2")) +
    scale_y_continuous(limits = c(0, 345), breaks = c(0, 100, 200, 300), expand = expansion(mult = c(0, 0.02))) +
    labs(x = NULL, y = "BY-selected records") +
    theme_v2() +
    theme(panel.grid.major.x = element_blank())

  # b: Leave-one-partition effects (Norman + Replogle BY selections)
  extract_omit <- function(df, lbl) {
    sub <- df %>% filter(q_BY <= 0.05)
    ocols <- grep("^omit_", names(sub), value = TRUE)
    sub %>% select(V_raw, all_of(ocols)) %>%
      pivot_longer(all_of(ocols), names_to = "part", values_to = "loo") %>%
      mutate(screen = lbl)
  }
  db <- bind_rows(extract_omit(nn, "Norman"), extract_omit(re, "Replogle")) %>%
    mutate(screen = factor(screen, levels = c("Norman", "Replogle")))
  pb <- ggplot(db, aes(V_raw, loo, colour = screen)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", linewidth = 0.35, colour = DISTGI$gray) +
    geom_point(size = 1.0, alpha = 0.30, stroke = 0) +
    scale_colour_manual(values = DS_COLS[c("Norman", "Replogle")]) +
    guides(colour = guide_legend(override.aes = list(size = 2.2, alpha = 1))) +
    scale_x_continuous(limits = c(-1.6, 1.6), breaks = c(-1, 0, 1), labels = lbl_minus) +
    scale_y_continuous(limits = c(-1.6, 1.6), breaks = c(-1, 0, 1), labels = lbl_minus) +
    labs(x = expression("Full " * italic(I)[V] * " in BY-selected records"),
         y = expression("Leave-one-out " * italic(I)[V])) +
    theme_v2()

  # c: Replogle guide concentration (full 36-pair family + refitted non-FDPS)
  nf <- read_v2("non_FDPS")
  cov <- read_v2("replogle_coverage")
  gcols <- setdiff(names(cov), "arm")
  is_fdps_arm <- grepl("FDPS", cov$arm)
  gem_fracs <- sapply(gcols, function(k) sum(cov[[k]][is_fdps_arm]) / sum(cov[[k]]))
  gem_note <- sprintf("GEM 1\u20136 FDPS share:\n%.1f\u2013%.1f%% of cells",
                      min(gem_fracs) * 100, max(gem_fracs) * 100)

  m_b  <- grepl("FDPSb", re$pair_id)
  m_o  <- grepl("FDPS", re$pair_id) & !m_b
  m_nf <- !grepl("FDPS", re$pair_id)
  lvls_c <- c("sgFDPSb\n(23 pairs)", "Other FDPS\n(2 pairs)",
              "Non-FDPS\n(11 pairs)", "Non-FDPS\n(refit)")
  dc <- tibble::tibble(
    grp = factor(rep(lvls_c, each = 2), levels = lvls_c),
    adj = factor(rep(c("BY", "BH"), 4), levels = c("BY", "BH")),
    cnt = c(sum(re$q_BY[m_b]  <= .05), sum(re$q_BH[m_b]  <= .05),
            sum(re$q_BY[m_o]  <= .05), sum(re$q_BH[m_o]  <= .05),
            sum(re$q_BY[m_nf] <= .05), sum(re$q_BH[m_nf] <= .05),
            sum(nf$q_BY       <= .05), sum(nf$q_BH       <= .05))
  )
  pc <- ggplot(dc, aes(grp, cnt, fill = adj)) +
    geom_vline(xintercept = 3.5, linetype = "dashed", linewidth = 0.35, colour = DISTGI$gray) +
    geom_col(position = position_dodge(width = 0.72), width = 0.64) +
    geom_text(aes(label = cnt), position = position_dodge(width = 0.72),
              vjust = -0.35, size = fs(8.0), colour = DISTGI$ink) +
    annotate("text", x = 2.48, y = 63, label = "Full family\n(7 BY / 72 BH)",
             size = fs(8.0), colour = DISTGI$gray, hjust = 0.5, lineheight = 0.95) +
    annotate("text", x = 2.48, y = 37, label = gem_note,
             size = fs(8.0), colour = DISTGI$ink, hjust = 0.5, lineheight = 0.95) +
    annotate("text", x = 4.02, y = 63, label = "Excl. FDPS\n(550 tests)",
             size = fs(8.0), colour = DISTGI$gray, hjust = 0.5, lineheight = 0.95) +
    scale_fill_manual(values = c(BY = DISTGI$replogle, BH = "#A8DEC9")) +
    scale_y_continuous(limits = c(0, 76), breaks = c(0, 20, 40, 60), expand = expansion(mult = c(0, 0.02))) +
    labs(x = NULL, y = "Selected records") +
    theme_v2() +
    theme(panel.grid.major.x = element_blank(),
          axis.text.x = element_text(size = 8.0, colour = DISTGI$ink, lineheight = 0.95))

  # d: Partition-balanced sample splits
  bs <- read_v2("blocked_split") %>% filter(score == "log")
  bs$stratum <- paste0(tools::toTitleCase(bs$dataset), " ", bs$stat)
  bs$stratum <- factor(bs$stratum, levels = rev(bs$stratum))
  bs$screen  <- factor(tools::toTitleCase(bs$dataset), levels = c("Norman", "Replogle", "Wessels"))
  pd <- ggplot(bs, aes(median, stratum, colour = screen)) +
    geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.35, colour = DISTGI$gray) +
    geom_segment(aes(x = lo, xend = hi, y = stratum, yend = stratum), linewidth = 0.85, lineend = "round") +
    geom_point(size = 2.2) +
    scale_colour_manual(values = DS_COLS) +
    scale_x_continuous(limits = c(-0.58, 0.04), breaks = seq(-0.5, 0, 0.1), labels = lbl_minus) +
    labs(x = "Split \u2212 shared", y = NULL) +
    theme_v2() +
    theme(panel.grid.major.y = element_blank())

  pg_render_both(file.path(OUT, "figS1.pdf"), file.path(OUT, "figS1.png"), 180, 128, function() {
    pg_head("a", "Within-partition resampling",     7.0, top = 4.5)
    pg_panel(pa,  2.5,  9.5, 84.5, 53.0)
    pg_head("b", "Leave-one-partition effects",    97.0, top = 4.5)
    pg_panel(pb, 92.5,  9.5, 84.5, 53.0)
    pg_head("c", "Replogle guide concentration",    7.0, top = 68.5)
    pg_panel(pc,  2.5, 73.5, 84.5, 53.0)
    pg_head("d", "Partition-balanced sample splits", 97.0, top = 68.5)
    pg_panel(pd, 92.5, 73.5, 84.5, 53.0)
  })
  cat("Fig. S1 OK\n")
}

## ============================================================================
## FIGURE S2 | Sampling depth & variance ratios (FIXED direction + 20 draws!)
## ============================================================================
draw_figS2 <- function() {
  dp <- read_v2("depth_discoveries")
  is_by4 <- tolower(as.character(dp$BY_four)) == "true"
  dp$cat <- factor(ifelse(is_by4, "22 BY candidates", "Other records"),
                   levels = c("Other records", "22 BY candidates"))

  make_sc <- function(ycol) {
    df <- dp %>% arrange(cat)
    ggplot(df, aes(V_sub, .data[[ycol]], colour = cat)) +
      geom_abline(slope = 1, intercept = 0, linetype = "dashed", linewidth = 0.35, colour = DISTGI$gray) +
      geom_point(aes(size = cat, alpha = cat), stroke = 0) +
      scale_colour_manual(values = c("Other records" = DISTGI$norman, "22 BY candidates" = DISTGI$pos)) +
      scale_size_manual(values = c("Other records" = 0.65, "22 BY candidates" = 1.65), guide = "none") +
      scale_alpha_manual(values = c("Other records" = 0.24, "22 BY candidates" = 0.95), guide = "none") +
      guides(colour = guide_legend(override.aes = list(size = 2.3, alpha = 1))) +
      scale_x_continuous(limits = c(-1.72, 1.72), breaks = seq(-1.5, 1.5, 0.5), labels = lbl_minus) +
      scale_y_continuous(limits = c(-1.72, 1.72), breaks = seq(-1.5, 1.5, 0.5), labels = lbl_minus) +
      labs(x = expression("Subset " * italic(I)[V]), y = expression("Resampled " * italic(I)[V])) +
      theme_v2()
  }
  pa <- make_sc("V_thin")
  pb <- make_sc("V_hyper")

  reps <- read_v2("depth_repeats") %>%
    mutate(method_f = factor(tools::toTitleCase(method), levels = c("Multinomial", "Hypergeometric")))
  METH_COLS <- c(Multinomial = DISTGI$norman, Hypergeometric = DISTGI$replogle)

  # c: Arm variance ratios across 20 draws (FIXED > 1.0 direction!)
  dc <- reps %>%
    select(rep, method_f, NT, Single, Double) %>%
    pivot_longer(c(NT, Single, Double), names_to = "arm", values_to = "ratio") %>%
    mutate(arm = factor(arm, levels = c("NT", "Single", "Double")),
           x_base = as.numeric(arm) + ifelse(method_f == "Multinomial", -0.16, 0.16),
           x_jit  = x_base + ((rep - 9.5) / 19) * 0.11)
  dc_med <- dc %>% group_by(arm, method_f, x_base) %>% summarise(med = median(ratio), .groups = "drop")
  pc <- ggplot(dc, aes(x_jit, ratio, colour = method_f)) +
    geom_hline(yintercept = 1.0, linetype = "dashed", linewidth = 0.35, colour = DISTGI$gray) +
    geom_point(size = 1.4, alpha = 0.55, stroke = 0) +
    geom_segment(data = dc_med, aes(x = x_base - 0.10, xend = x_base + 0.10, y = med, yend = med),
                 colour = DISTGI$ink, linewidth = 0.85, inherit.aes = FALSE) +
    scale_colour_manual(values = METH_COLS) +
    guides(colour = guide_legend(override.aes = list(size = 2.3, alpha = 1))) +
    scale_x_continuous(breaks = 1:3, labels = c("NT", "Single", "Double"), limits = c(0.55, 3.45)) +
    scale_y_continuous(limits = c(0.98, 1.52), breaks = seq(1.0, 1.5, 0.1)) +
    labs(x = NULL, y = "Median variance ratio\n(resampled / subset)") +
    theme_v2() +
    theme(panel.grid.major.x = element_blank())

  # d: Sign agreement with Original across 20 draws
  pd <- ggplot(reps, aes(rep + 1, agreement, colour = method_f, shape = method_f)) +
    geom_line(linewidth = 0.55) +
    geom_point(size = 1.6) +
    scale_colour_manual(values = METH_COLS) +
    scale_shape_manual(values = c(Multinomial = 16, Hypergeometric = 17)) +
    scale_x_continuous(breaks = c(1, 5, 10, 15, 20)) +
    scale_y_continuous(limits = c(0.67, 0.76), breaks = seq(0.68, 0.76, 0.02)) +
    labs(x = "Draw", y = "Sign agreement with Original") +
    theme_v2()

  pg_render_both(file.path(OUT, "figS2.pdf"), file.path(OUT, "figS2.png"), 180, 128, function() {
    pg_head("a", "Multinomial sampling",           7.0, top = 4.5)
    pg_panel(pa,  2.5,  9.5, 84.5, 53.0)
    pg_head("b", "Hypergeometric sampling",       97.0, top = 4.5)
    pg_panel(pb, 92.5,  9.5, 84.5, 53.0)
    pg_head("c", "Arm variance ratios",            7.0, top = 68.5)
    pg_panel(pc,  2.5, 73.5, 84.5, 53.0)
    pg_head("d", "Direction across repeated draws", 97.0, top = 68.5)
    pg_panel(pd, 92.5, 73.5, 84.5, 53.0)
  })
  cat("Fig. S2 OK\n")
}

## ============================================================================
## FIGURE S3 | Calibration, deep-tail null, full-family FWER/FDP & stress tests
## ============================================================================
draw_figS3 <- function() {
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
    theme_v2()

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
    theme_v2() +
    theme(axis.text = element_text(size = 8.6, colour = DISTGI$ink))

  # c & d: Global null FWER and Mixed-family FDP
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
      theme_v2() +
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
    theme_v2() +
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
    theme_v2() +
    theme(panel.grid.major.x = element_blank())

  pg_render_both(file.path(OUT, "figS3.pdf"), file.path(OUT, "figS3.png"), 180, 182, function() {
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
  cat("Fig. S3 OK\n")
}

## ============================================================================
## FIGURE S4 | Alternative normalisation/scoring, program sizes & mean effects
## ============================================================================
draw_figS4 <- function() {
  # a: Alternative normalisation and scoring
  comp <- read_v2("TableS2_sensitivity") %>%
    filter(dataset == "norman", analysis %in% c("min20", "median", "zscore"))
  lbl_map <- c(min20 = "Default", median = "Median depth", zscore = "Gene z")
  da <- comp %>%
    mutate(cond = factor(lbl_map[analysis], levels = c("Default", "Median depth", "Gene z"))) %>%
    select(cond, BY, BH) %>%
    pivot_longer(c(BY, BH), names_to = "method", values_to = "count") %>%
    mutate(method = factor(method, levels = c("BY", "BH")))
  pa <- ggplot(da, aes(cond, count, fill = method)) +
    geom_col(position = position_dodge(width = 0.72), width = 0.66) +
    geom_text(aes(label = count), position = position_dodge(width = 0.72),
              vjust = -0.35, size = fs(8.0), colour = DISTGI$ink) +
    scale_fill_manual(values = BY_COLS) +
    scale_y_continuous(limits = c(0, 690), breaks = c(0, 200, 400, 600), expand = expansion(mult = c(0, 0.02))) +
    labs(x = NULL, y = "Norman selections") +
    theme_v2() +
    theme(panel.grid.major.x = element_blank())

  # b: Program membership (retained genes per Hallmark program)
  set.seed(20261215)
  genes <- read_v2("genes") %>%
    mutate(screen = factor(tools::toTitleCase(dataset), levels = c("Norman", "Replogle", "Wessels")),
           x_jit = as.numeric(screen) + runif(n(), -0.18, 0.18))
  g_med <- genes %>% group_by(screen) %>% summarise(med = median(retained), x = as.numeric(first(screen)), .groups = "drop")
  pb <- ggplot(genes, aes(x_jit, retained, colour = screen)) +
    geom_point(size = 1.6, alpha = 0.60, stroke = 0) +
    geom_segment(data = g_med, aes(x = x - 0.25, xend = x + 0.25, y = med, yend = med),
                 colour = DISTGI$ink, linewidth = 0.9, inherit.aes = FALSE) +
    scale_colour_manual(values = DS_COLS, guide = "none") +
    scale_x_continuous(breaks = 1:3, labels = c("Norman", "Replogle", "Wessels"), limits = c(0.5, 3.5)) +
    scale_y_continuous(limits = c(0, 210), breaks = seq(0, 200, 50)) +
    labs(x = NULL, y = "Retained genes per program") +
    theme_v2() +
    theme(panel.grid.major.x = element_blank())

  # c: Small estimated mean interactions (144 Norman BH records with bootstrap CIs)
  sm <- read_v2("small_mean") %>% arrange(M) %>% mutate(rank = seq_len(n()))
  pc <- ggplot(sm, aes(rank, M)) +
    geom_hline(yintercept = c(-0.20, 0.20), linetype = "dashed", linewidth = 0.35, colour = DISTGI$pos) +
    geom_segment(aes(x = rank, xend = rank, y = M_lo, yend = M_hi), linewidth = 0.30, colour = "#8EB2C9") +
    geom_point(size = 0.75, colour = DISTGI$ink, stroke = 0) +
    scale_x_continuous(breaks = seq(0, 150, 25)) +
    scale_y_continuous(breaks = seq(-0.5, 0.5, 0.5), labels = lbl_minus) +
    labs(x = expression("Record rank by estimated " * italic(M)), y = expression(italic(M) * " (NT SD units)")) +
    theme_v2()

  # d: Single-arm mean effects
  pd <- ggplot(sm, aes(mean_A, mean_B)) +
    geom_hline(yintercept = 0, linewidth = 0.35, colour = DISTGI$gray) +
    geom_vline(xintercept = 0, linewidth = 0.35, colour = DISTGI$gray) +
    geom_point(size = 1.65, alpha = 0.72, colour = DISTGI$norman, stroke = 0) +
    scale_x_continuous(breaks = seq(-1.5, 1.0, 0.5), labels = lbl_minus) +
    scale_y_continuous(breaks = seq(-2.0, 1.0, 1.0), labels = lbl_minus) +
    labs(x = "A \u2212 NT (NT SD units)", y = "B \u2212 NT (NT SD units)") +
    theme_v2()

  pg_render_both(file.path(OUT, "figS4.pdf"), file.path(OUT, "figS4.png"), 180, 126, function() {
    pg_head("a", "Alternative normalisation and scoring", 7.0, top = 4.5)
    pg_panel(pa,  2.5,  9.5, 84.5, 52.0)
    pg_head("b", "Program membership",                   97.0, top = 4.5)
    pg_panel(pb, 92.5, 12.5, 84.5, 49.0)
    pg_head("c", "Small estimated mean interactions",     7.0, top = 67.5)
    pg_panel(pc,  2.5, 73.5, 84.5, 51.0)
    pg_head("d", "Single-arm mean effects",              97.0, top = 67.5)
    pg_panel(pd, 92.5, 73.5, 84.5, 51.0)
  })
  cat("Fig. S4 OK\n")
}

## ============================================================================
## FIGURE S5 | Paired 2 x 2 downsampling sensitivity (Norman, 100 repeats)
## ============================================================================
draw_figS5 <- function() {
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
      theme_v2() +
      theme(panel.grid.major.y = element_blank())
  }

  pa <- mk_cap_panel("narrow_frac")
  pb <- mk_cap_panel("wide_frac")

  dif <- read_v2("paired") %>%
    filter(analysis == "gamma") %>%
    mutate(
      stratum = factor(ifelse(stat == "narrow_frac", "Narrow", "Wide"), levels = c("Wide", "Narrow")),
      lbl = fmt_minus(sprintf("%+.3f", median))
    )
  pc <- ggplot(dif, aes(median, stratum)) +
    geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.35, colour = DISTGI$gray) +
    geom_segment(aes(x = lo, xend = hi, y = stratum, yend = stratum), linewidth = 0.95, lineend = "round", colour = DISTGI$norman) +
    geom_point(size = 2.5, colour = "white", fill = DISTGI$norman, shape = 21, stroke = 0.7) +
    geom_text(aes(label = lbl), vjust = -1.1, size = fs(8.0), colour = DISTGI$ink) +
    scale_x_continuous(limits = c(-0.25, 0.05), breaks = seq(-0.2, 0.0, 0.1), labels = lbl_minus) +
    labs(x = expression(italic("γ")[shared] ~ "−" ~ italic("γ")[split]), y = NULL) +
    theme_v2() +
    theme(panel.grid.major.y = element_blank())

  pg_render_both(file.path(OUT, "figS5.pdf"), file.path(OUT, "figS5.png"), 180, 74, function() {
    pg_head("a", "Narrower single arms",        7.0, top = 4.5)
    pg_panel(pa,   1.5, 10.5, 59.0, 61.5)
    pg_head("b", "Wider single arms",          68.0, top = 4.5)
    pg_panel(pb,  62.5, 10.5, 59.0, 61.5)
    pg_head("c", "Paired capping interaction", 129.0, top = 4.5)
    pg_panel(pc, 123.5, 16.5, 54.5, 55.5)
  })
  cat("Fig. S5 OK\n")
}

draw_figS1()
draw_figS2()
draw_figS3()
draw_figS4()
draw_figS5()
