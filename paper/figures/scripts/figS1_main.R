## Fig. S1 | Calibration across nulls, Wessels q distribution, and Replogle FDPS anchor (180 x 154 mm)
source("scripts/R/theme_distgi.R"); source("scripts/R/data_loaders.R"); source("scripts/R/layout_pg.R")
suppressMessages({library(grid); library(ggplot2); library(plotgardener)})
th <- theme_distgi(base = 9.5); H <- 134

## ---- a Calibration across 5 nulls (open = alpha 0.01, filled = alpha 0.05) -
st <- read_tbl("calibration_study.tsv"); ms <- read_tbl("calibration_matched_summary.tsv")
cm <- rbind(
  data.frame(null = tools::toTitleCase(ms$dataset), config = "matched", alpha = ms$alpha,
             fpr = ms$fpr, lo = ms$ci_lo, hi = ms$ci_hi, stringsAsFactors = FALSE),
  data.frame(null = st$dist, config = st$config, alpha = st$alpha,
             fpr = st$fpr, lo = st$ci_lo, hi = st$ci_hi, stringsAsFactors = FALSE)
)
cm <- cm[!is.na(cm$fpr), ]
null_map <- c(Norman = "Norman", Replogle = "Replogle",
              gaussian = "Gaussian", lognorm = "Lognormal", t6 = "t (df = 6)")
cm$null_lab <- factor(null_map[cm$null], levels = rev(unname(null_map)))
cm$grp  <- factor(ifelse(cm$null %in% c("Norman", "Replogle"), "matched to data", "parametric"),
                  levels = c("matched to data", "parametric"))
cm$alpha_f <- factor(sprintf("\u03b1 = %.2f", cm$alpha), levels = c("\u03b1 = 0.01", "\u03b1 = 0.05"))
# Dodge balanced (+0.17, upper) vs unbalanced (-0.17, lower) cleanly on y
cm$y_pos <- as.numeric(cm$null_lab) + ifelse(cm$config == "balanced", 0.17,
                                      ifelse(cm$config == "unbalanced", -0.17, 0))

pa <- ggplot(cm, aes(fpr, y_pos)) +
  geom_vline(xintercept = .01, linetype = "22", linewidth = .30, colour = "#9AA5B1") +
  geom_vline(xintercept = .05, linetype = "22", linewidth = .35, colour = DISTGI$gray) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.09, linewidth = .40, colour = DISTGI$ink) +
  geom_point(aes(colour = grp, fill = ifelse(alpha == 0.01, "white", as.character(grp)),
                 shape = alpha_f), size = 2.2, stroke = 0.85) +
  # Subtle leader ticks anchoring balanced / unbalanced explicitly to Gaussian upper/lower rows
  annotate("segment", x = 0.086, xend = 0.119, y = 3.17, yend = 3.24, linewidth = 0.25, colour = DISTGI$gray) +
  annotate("segment", x = 0.115, xend = 0.119, y = 2.83, yend = 2.76, linewidth = 0.25, colour = DISTGI$gray) +
  annotate("text", x = 0.122, y = 3.25, label = "balanced", hjust = 0, size = fs(8.0), colour = DISTGI$gray) +
  annotate("text", x = 0.122, y = 2.75, label = "unbalanced", hjust = 0, size = fs(8.0), colour = DISTGI$gray) +
  scale_colour_manual(values = c("matched to data" = DISTGI$norman, parametric = DISTGI$pos)) +
  scale_fill_manual(values = c("matched to data" = DISTGI$norman, parametric = DISTGI$pos, white = "white"),
                    guide = "none") +
  scale_shape_manual(values = c("\u03b1 = 0.01" = 21, "\u03b1 = 0.05" = 16)) +
  scale_y_continuous(breaks = 1:5,
                     labels = c(expression(italic(t) * " (df = 6)"), "Lognormal", "Gaussian", "Replogle", "Norman")) +
  scale_x_continuous(breaks = c(0, .05, .10, .15), labels = c("0.00", "0.05", "0.10", "0.15")) +
  coord_cartesian(xlim = c(0, .185), ylim = c(0.55, 5.45)) +
  labs(x = "empirical FPR", y = NULL) + th +
  guides(colour = guide_legend(order = 1, override.aes = list(shape = 16, size = 2.2)),
         shape  = guide_legend(order = 2, override.aes = list(colour = DISTGI$ink, fill = c("white", DISTGI$ink), size = 2.2))) +
  theme(legend.position = "top", legend.justification = "center",
        legend.box = "vertical", legend.spacing.y = unit(0.1, "mm"),
        legend.margin = margin(0, 0, 0.4, 0, "mm"), legend.box.margin = margin(-1.2, 0, -0.4, 0, "mm"),
        legend.text = element_text(size = 8.0),
        panel.grid.major.y = element_blank(),
        plot.margin = margin(1, 2, 1, 1, "mm"))

## ---- b Wessels q_BH distribution (full range 0–1) --------------------------
ws <- read_tbl("dispersion_calibrated_wessels.tsv")
pb <- ggplot(ws, aes(q_BH)) +
  geom_histogram(bins = 40, fill = DISTGI$wessels, colour = NA, alpha = .55) +
  geom_vline(xintercept = .05, linetype = "22", linewidth = .4, colour = DISTGI$pos) +
  annotate("text", x = .95, y = Inf, hjust = 1, vjust = 1.6, size = fs(8.0), colour = DISTGI$wessels,
           parse = TRUE, label = sprintf("'min ' * italic(q) == '%.3f'", min(ws$q_BH))) +
  scale_x_continuous(limits = c(0, 1), breaks = c(0, .5, 1)) +
  labs(x = expression(italic(q)[BH] * " (Wessels)"), y = "pair-program records") + th +
  theme(legend.position = "none")

## ---- c Replogle FDPS anchor breakdown (12 well-spaced 8 pt rows) -----------
fd <- read.delim("data_cache/fig2f_replogle_bh_pairs.tsv", check.names = FALSE)
fd$anchor <- ifelse(grepl("sgFDPSb", fd$construct), "FDPSb",
             ifelse(grepl("sgFDPSa", fd$construct), "FDPSa", "other"))
split_pair <- function(s) {
  g <- sub("^D:", "", s); g <- strsplit(g, "\\|")[[1]]; g <- sub("^sg", "", g)
  keep <- setdiff(g, c("FDPSa", "FDPSb"))
  if (length(keep) == 1) keep else paste(keep, collapse = "/")
}
fd$partner <- vapply(fd$construct, split_pair, character(1))
ord <- fd[order(fd$V_raw), ]; fd$partner <- factor(fd$partner, levels = unique(ord$partner))
pc <- ggplot(fd, aes(V_raw, partner)) +
  geom_vline(xintercept = 0, linewidth = .35, colour = DISTGI$gray) +
  geom_point(aes(colour = anchor, shape = q_BY <= .05), size = 2.4, alpha = 0.90) +
  scale_colour_manual(values = c(FDPSb = DISTGI$pos, FDPSa = DISTGI$wessels, other = DISTGI$gray),
                      labels = c(FDPSb = "sgFDPSb", FDPSa = "sgFDPSa", other = "Other pairs")) +
  scale_shape_manual(values = c(`TRUE` = 18, `FALSE` = 16), labels = c(`TRUE` = "BY \u2264 0.05", `FALSE` = "BH only")) +
  labs(x = expression("variance interaction " * italic(I)[V]), y = NULL) + th +
  theme(legend.position = "top", legend.justification = "center",
        legend.margin = margin(0, 0, 0.4, 0, "mm"), legend.box.margin = margin(-1.2, 0, -0.4, 0, "mm"),
        legend.text = element_text(size = 8.0), legend.title = element_blank(),
        panel.grid.major.y = element_line(colour = "#EEF1F5", linewidth = 0.35),
        plot.margin = margin(1, 2, 1, 1, "mm"))

draw_s1 <- function() {
  # Strict 4.5 mm clear white gutter before b (letter at 101.0 vs pa right edge 96.5)
  pg_head("a", "Calibration across nulls", 8.0, top = 4.0)
  pg_panel(pa,  6.5,  8.0, 90.0, 50.0)
  pg_head("b", "Wessels q-value distribution", 106.2, top = 4.0)
  pg_panel(pb, 103.5, 18.2, 73.0, 39.8)
  pg_head("c", "FDPS-associated discoveries", 8.0, top = 62.5)
  pg_panel(pc,  6.5, 66.5, 170.0, 64.5)
}
out <- "supplementary/figS1.pdf"
pg_render_both(out, "supplementary/figS1.png", 180, H, draw_s1)
# Export complete Supplementary Source Data for Fig. S1
s1_cal <- setNames(cm[, c("null_lab", "config", "alpha", "fpr", "lo", "hi", "grp")],
                   c("null", "config", "alpha", "fpr", "ci_lo", "ci_hi", "group"))
s1_ws  <- setNames(ws[, c("pair_id", "program", "V_raw", "M", "p", "q_BH", "q_BY")],
                   c("pair_id", "program", "I_V", "M", "p", "q_BH", "q_BY"))
pmap <- load_cache("replogle_program_map.tsv")
pm_vec <- setNames(pmap$program_name, as.character(pmap$program_index))
fd$program_name <- unname(pm_vec[as.character(fd$program)])
stopifnot(!any(is.na(fd$program_name)))
nr <- read_tbl("_stage2/calibration_study_norman_ratio.tsv")
s1_nr <- data.frame(
  config = nr$config, dist = nr$dist, arm_sizes = "NT=970, A=50, B=50, AB=25",
  M = nr$M, B = nr$B, alpha = nr$alpha, n_false = nr$n_false, fpr = nr$fpr,
  ci_lo = nr$ci_lo, ci_hi = nr$ci_hi, p_min = nr$p_min, p_median = nr$p_median,
  stringsAsFactors = FALSE
)
s1_fd  <- setNames(fd[, c("construct", "partner", "anchor", "program", "program_name", "V_raw", "M", "q_BH", "q_BY")],
                   c("construct", "partner", "anchor", "program", "program_name", "I_V", "M", "q_BH", "q_BY"))
pg_source_data(list(calibration_all = s1_cal, norman_ratio_stress = s1_nr,
                    wessels_qvalues = s1_ws, replogle_fdps = s1_fd),
               "../source_data/SourceData_FigS1.xlsx")
cat("figS1 ok\n")
