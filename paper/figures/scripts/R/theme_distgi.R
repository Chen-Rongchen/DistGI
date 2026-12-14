## DistGI figure theme: NPG-inspired steel blue, teal, lilac, and coral palette
DISTGI <- list(
  norman   = "#3B7EA1", replogle = "#00A087", wessels = "#7E6AA8",
  norman_lt = "#C5DDEB", replogle_lt = "#BFE6DF", wessels_lt = "#D5CEE6",
  pos = "#E64B35", neg = "#3C5488", accent = "#00A087", accent_lt = "#D8F2ED",
  ink = "#1F2933", gray = "#616E7C", light = "#EEF1F5",
  card = "#F5F7FA", border = "#D9E2EC"
)
ds_col <- function(tag) unname(DISTGI[[tag]])
ds_lt  <- function(tag) unname(DISTGI[[paste0(tag, "_lt")]])
fs <- function(pt) pt / 2.845            # pt -> ggplot text size

theme_distgi <- function(base = 7.5, family = "Arial") {
  theme_minimal(base_size = base, base_family = family) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(linewidth = 0.2, colour = DISTGI$light),
      axis.line = element_line(linewidth = 0.3, colour = DISTGI$ink),
      axis.ticks = element_line(linewidth = 0.3, colour = DISTGI$ink),
      axis.text = element_text(size = base - 1, colour = DISTGI$ink),
      axis.title = element_text(size = base, colour = DISTGI$ink),
      plot.title = element_text(size = base + 0.5, hjust = 0, colour = DISTGI$ink),
      legend.title = element_blank(),
      legend.text = element_text(size = base - 1, colour = DISTGI$ink),
      legend.key.size = unit(3, "mm"),
      legend.background = element_blank(),
      strip.text = element_text(size = base, colour = DISTGI$ink),
      plot.margin = margin(1, 1, 1, 1)
    )
}

## Base-R mean +/- 1 SD summary (no Hmisc dependency)
mean_sd <- function(x) data.frame(y = mean(x), ymin = mean(x) - sd(x), ymax = mean(x) + sd(x))
