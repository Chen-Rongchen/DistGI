## Fig. 3 | Shared error and sampling precision induce apparent buffering (180 × 142 mm)
source("scripts/R/theme_distgi.R"); source("scripts/R/data_loaders.R"); source("scripts/R/layout_pg.R")
suppressMessages({library(ggplot2); library(plotgardener); library(ggdist); library(grid)})
th <- theme_distgi(base = 9.5)

ORD <- c("Wessels \nnarrower", "Wessels \nwider",
         "Norman \nnarrower", "Norman \nwider")

## ---- a Coefficient matrix (with explicit "Coefficient products" group label)
coef_df <- data.frame(
  term = factor(rep(c("S[A]", "S[B]", "I[V]", "S[A]~I[V]", "S[B]~I[V]"), each = 4),
                levels = rev(c("S[A]", "S[B]", "I[V]", "S[A]~I[V]", "S[B]~I[V]"))),
  arm  = factor(rep(c("NT", "A", "B", "AB"), times = 5), levels = c("NT", "A", "B", "AB")),
  v = c(-1, 1, 0, 0,  -1, 0, 1, 0,  1, -1, -1, 1,  -1, -1, 0, 0,  -1, 0, -1, 0))
y_map <- c("S[A]" = 5.45, "S[B]" = 4.45, "I[V]" = 3.45, "S[A]~I[V]" = 1.90, "S[B]~I[V]" = 0.90)
coef_df$ypos <- y_map[as.character(coef_df$term)]
coef_df$lab <- ifelse(coef_df$v == 0, "0", ifelse(coef_df$v > 0, "+1", "\u22121"))
pa <- ggplot(coef_df, aes(arm, ypos, fill = factor(v))) +
  geom_tile(height = 0.88, width = 0.92, colour = "white", linewidth = .6) +
  annotate("text", x = 2.5, y = 2.68, label = "Coefficient products",
           size = fs(8.0), fontface = "bold", colour = DISTGI$gray) +
  geom_text(aes(label = lab), size = fs(8.0),
            colour = ifelse(coef_df$v == 0, DISTGI$ink, "white")) +
  scale_fill_manual(values = c(`-1` = DISTGI$neg, `0` = DISTGI$light, `1` = DISTGI$pos)) +
  scale_y_continuous(breaks = c(0.90, 1.90, 3.45, 4.45, 5.45),
                     labels = parse(text = c("italic(S)[B]~italic(I)[V]", "italic(S)[A]~italic(I)[V]",
                                             "italic(I)[V]", "italic(S)[B]", "italic(S)[A]")),
                     limits = c(0.35, 6.00), expand = c(0, 0)) +
  labs(x = NULL, y = NULL) +
  th + theme(legend.position = "none", panel.grid = element_blank(), axis.text.y = element_text(size = 8.8))

## ---- b Variance-constrained conditional null ------------------------------
q6 <- load_q6()
strata <- data.frame(
  dataset = rep(c("wessels", "norman"), each = 2),
  key = c("narrow_frac", "wide_frac", "narrow_frac", "wide_frac"),
  grp = c("Wessels \nnarrower", "Wessels \nwider",
          "Norman \nnarrower", "Norman \nwider"))
mk <- function(scheme) do.call(rbind, lapply(seq_len(nrow(strata)), function(i) {
  s <- strata[i, ]
  data.frame(grp = s$grp, frac = q6[[s$key]][q6$dataset == s$dataset & q6$scheme == scheme])
}))
null_d <- mk("null"); obs_d <- aggregate(frac ~ grp, mk("observed"), function(x) x[1])
null_d$grp <- factor(null_d$grp, levels = rev(ORD)); obs_d$grp <- factor(obs_d$grp, levels = rev(ORD))
pb <- ggplot(null_d, aes(frac, grp)) +
  stat_halfeye(aes(fill = grp), .width = c(.5, .95), alpha = .42, point_alpha = 0,
               colour = DISTGI$gray, linewidth = .3, scale = .5) +
  geom_point(data = obs_d, shape = 18, size = 2.0, colour = DISTGI$ink) +
  annotate("segment", x = .875, xend = .875, y = .62, yend = 4.78, linewidth = .25,
           linetype = "22", colour = DISTGI$gray) +
  annotate("text", x = .862, y = .52, hjust = 1, vjust = 0, label = "87.5%",
           size = fs(8.0), colour = DISTGI$gray) +
  scale_fill_manual(values = c("Wessels \nnarrower" = DISTGI$wessels,
                               "Wessels \nwider" = DISTGI$wessels,
                               "Norman \nnarrower" = DISTGI$norman,
                               "Norman \nwider" = DISTGI$norman)) +
  scale_y_discrete(expand = c(0, 0)) +
  scale_x_continuous(breaks = c(.4, .6, .8, 1)) +
  coord_cartesian(xlim = c(.38, 1.02), ylim = c(0.45, 5.00), expand = FALSE) +
  labs(x = "fraction buffering", y = NULL) +
  th + theme(legend.position = "none", plot.margin = margin(1, 2, 1, 1, "mm"))

## ---- c Paired arm-level sample splitting ---------------------------------
hc <- q6[q6$scheme == "half_coupled", ]; hd <- q6[q6$scheme == "half_decoupled", ]
pair <- rbind(
  data.frame(rep = hc$rep, ds = hc$dataset, stratum = "narrower",
             coupled = hc$narrow_frac, separate = hd$narrow_frac),
  data.frame(rep = hc$rep, ds = hc$dataset, stratum = "wider",
             coupled = hc$wide_frac, separate = hd$wide_frac))
pair$grp <- factor(sprintf("%s \n%s", tools::toTitleCase(pair$ds), pair$stratum), levels = rev(ORD))
med <- aggregate(cbind(coupled, separate) ~ grp, pair, median)
dlt <- aggregate(cbind(d = separate - coupled) ~ grp, pair, median)
med$d <- dlt$d[match(med$grp, dlt$grp)]
pc <- ggplot() +
  geom_segment(data = pair, aes(x = coupled, xend = separate, y = grp, yend = grp),
               colour = "#C9D3DA", linewidth = .25, alpha = .35) +
  geom_segment(data = med, aes(x = coupled, xend = separate, y = grp, yend = grp),
               colour = "#9AA5B1", linewidth = .55) +
  geom_point(data = med, aes(coupled, grp, colour = "shared"), size = 1.7) +
  geom_point(data = med, aes(separate, grp, colour = "separate"), size = 1.7) +
  geom_text(data = med, aes((coupled + separate) / 2, grp,
                            label = sub("= -", "= \u2212", sprintf("\u0394 = %.2f", d))),
            vjust = -1.2, size = fs(8.0), colour = DISTGI$ink) +
  scale_y_discrete(expand = c(0, 0)) +
  scale_colour_manual(values = c(shared = DISTGI$ink, separate = DISTGI$accent)) +
  scale_x_continuous(breaks = c(.4, .6, .8, 1)) +
  coord_cartesian(xlim = c(.34, 1.02), ylim = c(0.45, 5.00), expand = FALSE) +
  labs(x = "fraction buffering", y = NULL) +
  th +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
        legend.position = "none", plot.margin = margin(1, 2, 1, 1, "mm"))

## ---- d Paired 2x2 downsampling profile -----------------------------------
nt <- read_tbl("nt_counterfactual_summary.tsv")
nt <- nt[nt$kind == "coupled" & nt$stat %in% c("narrow_frac", "wide_frac"), ]
pick <- function(cond, stat, col = "median") nt[[col]][nt$condition == cond & nt$stat == stat]
d_d <- data.frame(
  stat = rep(c("narrow_frac", "wide_frac"), each = 4),
  nt_state = rep(c("full", "capped", "full", "capped"), 2),
  others_state = rep(c("full", "full", "capped", "capped"), 2))
conds <- c("full", "nt_capped", "other_capped", "all_capped")
d_d$y  <- c(sapply(conds, pick, stat = "narrow_frac"), sapply(conds, pick, stat = "wide_frac"))
d_d$lo <- c(sapply(conds, pick, stat = "narrow_frac", col = "lo"),
            sapply(conds, pick, stat = "wide_frac", col = "lo"))
d_d$hi <- c(sapply(conds, pick, stat = "narrow_frac", col = "hi"),
            sapply(conds, pick, stat = "wide_frac", col = "hi"))
d_d$stat_lab <- factor(ifelse(d_d$stat == "narrow_frac", "both narrower", "both wider"),
                       levels = c("both narrower", "both wider"))
d_d$others_state <- factor(d_d$others_state, levels = c("full", "capped"))
d_d$nt_state <- factor(d_d$nt_state, levels = c("full", "capped"))
pd <- ggplot(d_d, aes(others_state, y, colour = stat_lab, linetype = nt_state, group = interaction(stat, nt_state))) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0, linewidth = .3,
                position = position_dodge(width = .16)) +
  geom_line(linewidth = .45, position = position_dodge(width = .16)) +
  geom_point(size = 1.5, position = position_dodge(width = .16)) +
  scale_colour_manual(values = c("both narrower" = DISTGI$pos, "both wider" = DISTGI$neg)) +
  scale_linetype_manual(values = c(full = "solid", capped = "22"),
                        labels = c(full = "NT: full", capped = "NT: capped")) +
  coord_cartesian(ylim = c(.46, 1)) +
  scale_y_continuous(breaks = c(.6, .8, 1)) +
  labs(x = "non-control arms", y = "fraction buffering") +
  th + theme(legend.position = "none", plot.margin = margin(1, 2, 1, 1, "mm"))

## ---- e Paired capping changes and 2x2 interaction forest -----------------
fac <- read_tbl("nt_counterfactual_factorial.tsv")
fac <- fac[fac$kind == "coupled" & fac$stat %in% c("narrow_frac", "wide_frac"), ]
fac$term <- factor(fac$term, levels = c("NT_only", "other_only", "both", "interaction"))
fac$stat_lab <- factor(ifelse(fac$stat == "narrow_frac", "both narrower", "both wider"),
                       levels = c("both narrower", "both wider"))
fac$ypos <- as.numeric(fac$term) + ifelse(fac$stat_lab == "both narrower", .16, -.16)
pe <- ggplot(fac, aes(median, ypos, colour = stat_lab)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = 3.55, ymax = 4.45,
           fill = DISTGI$light, alpha = .8) +
  geom_vline(xintercept = 0, linewidth = .3, colour = DISTGI$gray) +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = 0, linewidth = .35, orientation = "y") +
  geom_point(size = 1.5) +
  scale_y_continuous(breaks = 1:4,
                     labels = c("NT only", "Non-control arms", "All arms", "Capping interaction")) +
  scale_colour_manual(values = c("both narrower" = DISTGI$pos, "both wider" = DISTGI$neg)) +
  coord_cartesian(xlim = c(-0.30, 0.24)) +
  labs(x = "change in buffering fraction", y = NULL) +
  th + theme(legend.position = "none", plot.margin = margin(1, 2, 1, 1, "mm"))

## ---- Render figure and export Source Data --------------------------------
mark <- function(x, y, pch, col, size = 1.5) {
  pushViewport(viewport(x = unit(x, "mm"), y = unit(y, "mm"), width = unit(1, "mm"), height = unit(1, "mm")))
  grid.points(.5, .5, pch = pch, size = unit(size, "mm"), gp = gpar(col = col, fill = col))
  popViewport()
}
gline <- function(x0, x1, y_bottom, col, lwd = 1, h = 142) {
  plotSegments(x0 = x0, x1 = x1, y0 = h - y_bottom, y1 = h - y_bottom,
               default.units = "mm", linecolor = col, lwd = lwd)
}
glab <- function(x, y, txt, col, size = 8) {
  grid.text(txt, x = unit(x, "mm"), y = unit(y, "mm"), just = c("left", "centre"),
            gp = gpar(col = col, fontsize = size, fontfamily = "Arial"))
}

H3 <- 119
draw_fig3 <- function() {
  # Strict >= 4.0 mm clear gutter before every panel letter (b at 51.0, c at 114.5)
  pg_head("a", "Contrast coefficients", 8.0, top = 4.0)
  pg_panel(pa,  6.0, 13.0, 41.0, 46.5)
  pg_head("b", "Constrained null vs observed", 56.2, top = 4.0)
  pg_panel(pb, 53.0, 13.0, 57.5, 46.5)
  pg_head("c", "Sample splitting", 119.7, top = 4.0)
  pg_panel(pc, 117.5, 13.0, 58.5, 46.5)
  ## c legend strictly BELOW panel title and centered ABOVE panel c plot area (keeps b/c rows 100% aligned)
  gp_l <- gpar(fontfamily = "Arial", fontsize = 8.0)
  w1 <- convertWidth(grobWidth(textGrob("shared sample",   gp = gp_l)), "mm", valueOnly = TRUE)
  w2 <- convertWidth(grobWidth(textGrob("separate sample", gp = gp_l)), "mm", valueOnly = TRUE)
  sym_g <- 2.2; mid_g <- 5.0
  tot_l <- sym_g + w1 + mid_g + sym_g + w2
  lx0   <- (117.5 + 58.5 / 2) - tot_l / 2
  ly_bot <- H3 - 10.2
  mark(lx0, ly_bot, 16, DISTGI$ink); glab(lx0 + sym_g, ly_bot, "shared sample", DISTGI$ink)
  lx2 <- lx0 + sym_g + w1 + mid_g
  mark(lx2, ly_bot, 16, DISTGI$accent); glab(lx2 + sym_g, ly_bot, "separate sample", DISTGI$accent)

  ## Row 2: d (single-row shared legend centered above both sub-panels; exact top/bottom alignment)
  pg_head("d", "Paired 2 \u00d7 2 downsampling", 8.0, top = 63.8)
  wn <- convertWidth(grobWidth(textGrob("narrower",   gp = gp_l)), "mm", valueOnly = TRUE)
  ww <- convertWidth(grobWidth(textGrob("wider",      gp = gp_l)), "mm", valueOnly = TRUE)
  wf <- convertWidth(grobWidth(textGrob("NT: full",   gp = gp_l)), "mm", valueOnly = TRUE)
  wc <- convertWidth(grobWidth(textGrob("NT: capped", gp = gp_l)), "mm", valueOnly = TRUE)
  ln_w <- 4.5; g_sym <- 1.6; g_in <- 5.0; g_grp <- 8.0
  tot_d <- (2.2 + g_sym + wn) + g_in + (2.2 + g_sym + ww) + g_grp +
           (ln_w + g_sym + wf) + g_in + (ln_w + g_sym + wc)
  dx <- (6.5 + 174.0) / 2 - tot_d / 2
  dy_b <- H3 - 70.0
  # Colour group: narrower (coral) / wider (navy)
  mark(dx + 1.1, dy_b, 16, DISTGI$pos, size = 1.7)
  glab(dx + 2.2 + g_sym, dy_b, "narrower", DISTGI$ink)
  dx <- dx + 2.2 + g_sym + wn + g_in
  mark(dx + 1.1, dy_b, 16, DISTGI$neg, size = 1.7)
  glab(dx + 2.2 + g_sym, dy_b, "wider", DISTGI$ink)
  dx <- dx + 2.2 + g_sym + ww + g_grp
  # Linetype group: NT: full (solid) / NT: capped (dashed)
  grid.segments(unit(dx, "mm"), unit(dy_b, "mm"), unit(dx + ln_w, "mm"), unit(dy_b, "mm"),
                gp = gpar(col = DISTGI$ink, lwd = 0.85, lty = "solid"))
  glab(dx + ln_w + g_sym, dy_b, "NT: full", DISTGI$ink)
  dx <- dx + ln_w + g_sym + wf + g_in
  grid.segments(unit(dx, "mm"), unit(dy_b, "mm"), unit(dx + ln_w, "mm"), unit(dy_b, "mm"),
                gp = gpar(col = DISTGI$ink, lwd = 0.85, lty = "22"))
  glab(dx + ln_w + g_sym, dy_b, "NT: capped", DISTGI$ink)

  pg_panel(pd,  6.5, 73.0, 77.5, 43.5)
  pg_panel(pe, 90.0, 73.0, 85.0, 43.5)
}

out_pdf <- "final/fig3.pdf"; dir.create("final", showWarnings = FALSE, recursive = TRUE)
pg_render_both(out_pdf, "final/fig3.png", 180, H3, draw_fig3)
split_raw <- read_tbl("q6_null_shared.tsv")
precision_raw <- read_tbl("_stage2/nt_counterfactual_repeats.tsv")
pg_source_data(list(coefficients = coef_df, null = null_d, paired = pair, split_raw = split_raw,
                    precision = d_d, factorial = fac, precision_raw = precision_raw), "../source_data/SourceData_Fig3.xlsx")
cat("fig3 merged ok\n")
