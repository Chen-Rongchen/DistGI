## Fig. 2 | Calibrated dispersion landscape and depth sensitivity (180 x 126 mm, 4 panels)
source("scripts/R/theme_distgi.R"); source("scripts/R/data_loaders.R"); source("scripts/R/layout_pg.R")
suppressMessages({library(ggplot2); library(plotgardener); library(ggrastr); library(grid)})
H <- 112; th <- theme_distgi(base = 9.5)

cal <- load_calibrated(); check_discoveries(); cal$sig <- cal$q_BH <= .05
agg <- do.call(rbind, lapply(c("wessels","norman","replogle"), function(t) {
  s <- cal[cal$dataset == t, ]
  data.frame(dataset = factor(tools::toTitleCase(t), levels = c("Wessels","Norman","Replogle")),
             tests = nrow(s), BH = sum(s$q_BH <= .05), BY = sum(s$q_BY <= .05))}))
bh <- cal[cal$dataset == "norman" & cal$q_BH <= .05, ]
n_small <- sum(abs(bh$M) <= .2); n_small_by <- sum(abs(bh$M) <= .2 & bh$q_BY <= .05)

## a discovery counts (dodged BH vs BY bars in matched neutral slate tones; n tests in y ticks)
a_d <- agg
a_d$ylab <- factor(sprintf("%s\n(%s)", a_d$dataset, format(a_d$tests, big.mark = ",")),
                   levels = sprintf("%s\n(%s)", levels(a_d$dataset),
                                    format(a_d$tests[match(levels(a_d$dataset), a_d$dataset)], big.mark = ",")))
a_long <- rbind(
  data.frame(ylab = a_d$ylab, method = "BH", count = a_d$BH),
  data.frame(ylab = a_d$ylab, method = "BY", count = a_d$BY)
)
# Reverse factor order inside dodge so BH renders on top and BY directly below it
a_long$method <- factor(a_long$method, levels = c("BY", "BH"))
pa <- ggplot(a_long, aes(count, ylab, fill = method)) +
  geom_col(position = position_dodge(width = 0.64), width = 0.56) +
  geom_text(aes(label = count, x = count + 22),
            position = position_dodge(width = 0.64), hjust = 0, size = fs(8), colour = DISTGI$ink) +
  scale_fill_manual(values = c(BH = "#B0C4D4", BY = "#334E68"),
                    breaks = c("BH", "BY"), name = NULL) +
  scale_x_continuous(breaks = c(0, 300, 600), expand = expansion(mult = c(0, 0))) +
  coord_cartesian(xlim = c(0, 800)) +
  labs(x = "discoveries", y = NULL) + th +
  theme(legend.position = "top", legend.justification = "center",
        legend.margin = margin(0, 0, 0.4, 0, "mm"), legend.box.margin = margin(-1.2, 0, -0.4, 0, "mm"),
        legend.text = element_text(size = 8), legend.key.size = unit(3.0, "mm"),
        panel.grid.major.y = element_blank(),
        axis.text.y = element_text(lineheight = 0.92),
        plot.margin = margin(1, 2, 1, 1, "mm"))

## b M vs I_V
pb <- ggplot(cal, aes(M, V_raw)) +
  annotate("rect", xmin = -.2, xmax = .2, ymin = -Inf, ymax = Inf, fill = DISTGI$light, alpha = .55) +
  geom_point_rast(data = cal[!cal$sig, ], colour = DISTGI$gray, size = .3, alpha = .12) +
  geom_point_rast(data = cal[cal$sig, ], aes(colour = dataset), size = .7, alpha = .75) +
  annotate("segment", x = 0, xend = 0, y = -Inf, yend = Inf, linewidth = .25, colour = DISTGI$gray) +
  annotate("segment", y = 0, yend = 0, x = -Inf, xend = Inf, linewidth = .25, colour = DISTGI$gray) +
  annotate("text", x = -1.5, y = 2.05, hjust = 0, size = fs(8), colour = DISTGI$gray, parse = TRUE,
           label = "'|' * italic(M) * '| \u2264 0.20'") +
  scale_colour_manual(values = c(wessels = DISTGI$wessels, norman = DISTGI$norman, replogle = DISTGI$replogle),
                      labels = c(wessels = "Wessels", norman = "Norman", replogle = "Replogle")) +
  scale_x_continuous(breaks = c(-1, 0, 1, 2)) + scale_y_continuous(breaks = c(-2, -1, 0, 1)) +
  coord_cartesian(xlim = c(-1.6, 2.45), ylim = c(-2.2, 2.2)) +
  labs(x = expression("mean interaction " * italic(M) * " (SD)"),
       y = expression("variance interaction " * italic(I)[V])) + th +
  guides(colour = guide_legend(override.aes = list(size = 1.6, alpha = 1))) +
  theme(legend.position = "top", legend.justification = "center",
        legend.margin = margin(0, 0, 0.4, 0, "mm"), legend.box.margin = margin(-1.2, 0, -0.4, 0, "mm"),
        legend.text = element_text(size = 8),
        plot.margin = margin(1, 2, 1, 1, "mm"))

## c calibration forest
st <- read_tbl("calibration_study.tsv"); ms <- read_tbl("calibration_matched_summary.tsv")
cm <- data.frame(null = tools::toTitleCase(ms$dataset), alpha = ms$alpha, fpr = ms$fpr, lo = ms$ci_lo, hi = ms$ci_hi)
cm <- cm[!is.na(cm$fpr), ]
cm$null <- factor(cm$null, levels = rev(c("Norman","Replogle")))
cm$grp <- "matched to data"
cm$alpha_f <- factor(sprintf("\u03b1 = %.2f", cm$alpha), levels = c("\u03b1 = 0.01", "\u03b1 = 0.05"))
pc <- ggplot(cm, aes(fpr, null)) +
  geom_vline(xintercept = .01, linetype = "22", linewidth = .30, colour = "#9AA5B1") +
  geom_vline(xintercept = .05, linetype = "22", linewidth = .35, colour = DISTGI$gray) +
  geom_errorbar(aes(xmin = lo, xmax = hi), orientation = "y", width = .18, linewidth = .45,
                colour = DISTGI$ink) +
  geom_point(aes(shape = alpha_f, fill = alpha_f), colour = DISTGI$norman, size = 2.1, stroke = 0.85) +
  scale_x_continuous(breaks = c(0, 0.05, 0.10)) +
  scale_shape_manual(values = c("\u03b1 = 0.01" = 21, "\u03b1 = 0.05" = 16)) +
  scale_fill_manual(values = c("\u03b1 = 0.01" = "white", "\u03b1 = 0.05" = DISTGI$norman)) +
  coord_cartesian(xlim = c(0, .105)) +
  labs(x = "empirical FPR", y = NULL) + th +
  guides(shape = guide_legend(title = NULL, override.aes = list(colour = DISTGI$norman, fill = c("white", DISTGI$norman))),
         fill = "none") +
  theme(legend.position = "top", legend.justification = "center",
        legend.text = element_text(size = 8),
        legend.key.width = unit(2.8, "mm"), legend.spacing.x = unit(0.8, "mm"),
        legend.margin = margin(0, 0, 0.4, 0, "mm"), legend.box.margin = margin(-1.2, 0, -0.4, 0, "mm"),
        panel.grid.major.y = element_blank(),
        axis.text.x = element_text(size = 8),
        plot.margin = margin(1, 2, 1, 1, "mm"))

## d depth sensitivity
dep <- read_tbl("norman_depth_sensitivity_summary.tsv"); cal_dep <- read_tbl("norman_depth_sensitivity_calibrated.tsv")
strata <- read_tbl("norman_depth_strata.tsv")
n_orig <- sum(cal_dep$qBH_orig_full <= .05)
dep_d <- data.frame(cond = factor(c("Original","Subset","Resampled"), levels = c("Original","Subset","Resampled")),
                    x = 1:3,
                    total = c(n_orig, dep$BH[dep$condition == "sub"], dep$BH[dep$condition == "thin"]),
                    kept  = c(n_orig, dep$BH_retained[dep$condition == "sub"], dep$BH_retained[dep$condition == "thin"]))
dep_d$frac <- dep_d$kept / n_orig
dep_d$new_n <- dep_d$total - dep_d$kept
dep_long <- rbind(
  data.frame(cond = dep_d$cond, x = dep_d$x, part = "Retained", n = dep_d$kept),
  data.frame(cond = dep_d$cond, x = dep_d$x, part = "New",      n = dep_d$new_n)
)
dep_long$part <- factor(dep_long$part, levels = c("New", "Retained"))
pd1 <- ggplot(dep_long) +
  geom_col(aes(x, n, fill = part), width = .34, position = "stack") +
  annotate("segment", x = 1.2, xend = 1.8, y = dep_d$kept[1], yend = dep_d$kept[2], linewidth = .3,
           linetype = "22", colour = DISTGI$gray) +
  annotate("segment", x = 2.2, xend = 2.8, y = dep_d$kept[2], yend = dep_d$kept[3], linewidth = .3,
           linetype = "22", colour = DISTGI$gray) +
  geom_text(data = dep_d, aes(x, total + 34, label = total), size = fs(8)) +
  annotate("text", x = c(2, 3), y = dep_d$total[c(2, 3)] + 108, size = fs(8), colour = DISTGI$ink,
           label = sprintf("%.1f%% kept", dep_d$frac[c(2, 3)] * 100)) +
  scale_fill_manual(values = c(Retained = DISTGI$norman, New = "#BFD7E7"),
                    breaks = c("Retained", "New")) +
  scale_x_continuous(breaks = 1:3, labels = c("Original", "Subset", "Resampled")) +
  scale_y_continuous(limits = c(0, 740), expand = c(0, 0)) +
  labs(x = NULL, y = "BH discoveries") + th +
  theme(panel.grid.major.x = element_blank(),
        legend.position = "top", legend.justification = "center",
        legend.margin = margin(0, 0, 0.4, 0, "mm"), legend.box.margin = margin(-1.2, 0, -0.4, 0, "mm"),
        legend.text = element_text(size = 8.4), legend.key.size = unit(3.2, "mm"),
        plot.margin = margin(1, 2, 1, 1, "mm"))

st2 <- strata[strata$stratum %in% c("V<0","V>0"), ]
st2$stratum <- factor(st2$stratum, levels = c("V<0","V>0"), labels = c("I[V] < 0", "I[V] > 0"))
st2$condition <- factor(st2$condition, levels = c("sub","thin"), labels = c("Subset","Resampled"))
pd2 <- ggplot(st2, aes(frac, condition)) +
  geom_line(aes(group = stratum), colour = DISTGI$light, linewidth = 1.4) +
  geom_point(aes(colour = stratum), size = 2.2) +
  geom_text(aes(label = sprintf("%.0f%%", frac * 100)), vjust = -0.9, size = fs(8),
            colour = DISTGI$gray) +
  scale_colour_manual(values = c("I[V] < 0" = DISTGI$neg, "I[V] > 0" = DISTGI$pos),
                      labels = c("I[V] < 0" = expression(italic(I)[V] < 0), "I[V] > 0" = expression(italic(I)[V] > 0))) +
  scale_x_continuous(limits = c(0, .62), labels = function(x) paste0(x * 100, "%")) +
  labs(x = "fraction retained within stratum", y = NULL) + th +
  theme(panel.grid.major.y = element_blank(),
        legend.position = "top", legend.justification = "center",
        legend.margin = margin(0, 0, 0.4, 0, "mm"), legend.box.margin = margin(-1.2, 0, -0.4, 0, "mm"),
        legend.text = element_text(size = 8.8),
        plot.margin = margin(1, 2, 1, 1, "mm"))

draw_fig2 <- function() {
  # Strict >= 4.5 mm clear white gutter before every panel letter (b at 53.0, c at 132.0)
  pg_head("a", "Discovery landscape", 8.0, top = 4.0)
  pg_panel(pa,  6.0,  8.6, 42.5, 46.4)
  pg_head("b", "Mean and variance interactions", 58.2, top = 4.0)
  pg_panel(pb, 55.5,  8.6, 72.0, 46.4)
  pg_head("c", "Calibration", 137.2, top = 4.0)
  pg_panel(pc, 134.5, 8.6, 43.0, 46.4)
  pg_head("d", "Cell-selection and depth sensitivity", 8.0, top = 59.5)
  pg_panel(pd1, 6.5, 63.8, 86.5, 45.5)
  pg_panel(pd2, 99.0, 63.8, 75.5, 45.5)
}

out_pdf <- "final/fig2.pdf"; dir.create("final", showWarnings = FALSE, recursive = TRUE)
pg_render_both(out_pdf, "final/fig2.png", 180, H, draw_fig2)
pmap <- load_cache("replogle_program_map.tsv")
pm_vec <- setNames(pmap$program_name, as.character(pmap$program_index))
cal$program_name <- ifelse(cal$dataset == "replogle",
                           unname(pm_vec[as.character(cal$program)]),
                           as.character(cal$program))
stopifnot(!any(is.na(cal$program_name)))
scatter_out <- setNames(cal[, c("dataset","pair","program","program_name","M","V_raw","q_BH","q_BY","sig")],
                        c("dataset","pair","program","program_name","M","I_V","q_BH","q_BY","sig"))
pg_source_data(list(discoveries = agg, scatter = scatter_out,
                    calibration = cm[, c("null","alpha","fpr","lo","hi","grp")], depth = dep_d,
                    depth_strata = st2[, c("condition","stratum","frac")],
                    replogle_program_map = pmap),
               "../source_data/SourceData_Fig2.xlsx")
cat("fig2 ok\n")
