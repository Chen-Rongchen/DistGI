## Fig. S2 | Per-key effects of depth and cell selection
source("scripts/R/theme_distgi.R"); source("scripts/R/data_loaders.R"); source("scripts/R/layout_pg.R")
suppressMessages({library(ggplot2); library(plotgardener); library(dplyr); library(tidyr); library(grid); library(ggdist)})

dp <- read_tbl("norman_depth_sensitivity_calibrated.tsv")
vr <- read_tbl("norman_depth_variance_ratios.tsv")

pa <- ggplot(dp, aes(V_sub, V_thin)) +
  geom_hline(yintercept = 0, linewidth = .2, colour = DISTGI$gray) +
  geom_vline(xintercept = 0, linewidth = .2, colour = DISTGI$gray) +
  geom_abline(slope = 1, intercept = 0, linetype = "22", linewidth = .3, colour = DISTGI$pos) +
  geom_point(size = .22, alpha = .12, colour = DISTGI$norman) +
  annotate("text", x = -1.6, y = 1.6, label = sprintf("median change = %+.2f", median(dp$V_thin - dp$V_sub)), size = fs(8.5), colour = DISTGI$ink, hjust = 0) +
  scale_x_continuous(limits = c(-1.8, 1.8)) + scale_y_continuous(limits = c(-1.8, 1.8)) +
  labs(x = expression(italic(I)[V] ~ "at full depth (subset)"), y = expression(italic(I)[V] ~ "at matched depth")) +
  theme_distgi(base = 10)

dd <- dp %>% mutate(dir = ifelse(V_sub > 0, "I_V > 0", "I_V < 0"), d = V_thin - V_sub)
pb <- ggplot(dd, aes(d, dir, fill = dir)) +
  geom_vline(xintercept = 0, linewidth = .25, colour = DISTGI$gray) +
  stat_halfeye(alpha = .5, colour = NA, scale = .6, .width = .95) +
  scale_y_discrete(labels = c("I_V > 0" = expression(italic(I)[V] > 0), "I_V < 0" = expression(italic(I)[V] < 0))) +
  scale_fill_manual(values = c("I_V > 0" = DISTGI$pos, "I_V < 0" = DISTGI$neg)) +
  labs(x = expression("\u0394" * italic(I)[V] ~ "(matched \u2212 subset)"), y = NULL) +
  theme_distgi(base = 10) + theme(legend.position = "none")

vr$type <- ifelse(vr$arm == "NT", "NT", ifelse(startsWith(vr$arm, "AB:"), "AB", "A, B"))
vr$type <- factor(vr$type, levels = c("NT", "A, B", "AB"))
pc <- ggplot(vr, aes(type, k_thin_over_sub, fill = type)) +
  geom_hline(yintercept = 1, linetype = "22", linewidth = .25, colour = DISTGI$gray) +
  geom_boxplot(width = .5, outlier.size = .3, linewidth = .3, colour = DISTGI$ink) +
  scale_fill_manual(values = c(NT = DISTGI$light, "A, B" = DISTGI$light, AB = DISTGI$light)) +
  labs(x = NULL, y = "variance ratio (matched / subset)") +
  theme_distgi(base = 10) + theme(legend.position = "none")

draw <- function() {
  # Strict >= 4.0 mm clear gutter before every panel letter (b at 66.5, c at 125.0)
  pg_head("a", "Matched vs full depth", 8.0, top = 4.0)
  pg_panel(pa,   6.5, 9.0, 56.0, 54.0)
  pg_head("b", "Change by Subset sign", 71.7, top = 4.0)
  pg_panel(pb,  69.5, 9.0, 51.0, 54.0)
  pg_head("c", "Arm variance ratio", 130.2, top = 4.0)
  pg_panel(pc, 128.0, 9.0, 48.5, 54.0)
}
pg_render_both("supplementary/figS2.pdf", "supplementary/figS2.png", 180, 66, draw)
# Export complete Supplementary Source Data for Fig. S2
s2_rec <- data.frame(pair = dp$pair, program = dp$program,
                     I_V_orig = dp$V_orig_full, I_V_subset = dp$V_sub, I_V_matched = dp$V_thin,
                     delta_I_V = dp$V_thin - dp$V_sub,
                     q_BH_orig = dp$qBH_orig_full, q_BH_subset = dp$qBH_sub, q_BH_matched = dp$qBH_thin)
s2_vr  <- data.frame(arm = vr$arm, arm_class = as.character(vr$type), program = vr$program,
                     var_ratio_matched_over_subset = vr$k_thin_over_sub,
                     var_ratio_subset_over_orig = vr$k_sub_over_full)
pg_source_data(list(depth_records = s2_rec, arm_variance_ratios = s2_vr),
               "../source_data/SourceData_FigS2.xlsx")
cat("S2 ok\n")
