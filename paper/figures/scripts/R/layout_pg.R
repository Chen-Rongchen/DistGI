## Millimeter-grid plotgardener helpers for 180 mm publication figures
## Conventions:
##   1. Explicit default.units = "mm" for all layout calls.
##   2. plotgardener primitives take linecolor/lwd (not colour/linewidth).
##   3. Panel letters (14 pt bold) share baseline alignment with 8.5 pt panel titles.
PG_TOP  <- 5     # Default title baseline (mm)
PG_BODY <- 10    # Default panel body top (mm)

## Render a ggplot panel with optional bold tag and regular title
pg_panel <- function(p, x, y = PG_BODY, w, h, tag = NULL, title = NULL, tag_dx = -5.2, top = PG_TOP) {
  plotGG(p, x = x, y = y, width = w, height = h, just = c("left", "top"), default.units = "mm")
  if (!is.null(tag))
    plotText(tag, x = x + tag_dx, y = top - 1.85, just = c("left", "top"), fontsize = 14,
             fontface = "bold", fontfamily = "Arial", fontcolor = DISTGI$ink, default.units = "mm")
  if (!is.null(title))
    plotText(title, x = x, y = top, just = c("left", "top"), fontsize = 8.5,
             fontfamily = "Arial", fontcolor = DISTGI$ink, default.units = "mm")
  invisible(NULL)
}

## Render a panel tag and title without a ggplot object (for vector schematic panels)
pg_head <- function(tag, title, x, tag_dx = -5.2, top = PG_TOP) {
  plotText(tag, x = x + tag_dx, y = top - 1.85, just = c("left", "top"), fontsize = 14,
           fontface = "bold", fontfamily = "Arial", fontcolor = DISTGI$ink, default.units = "mm")
  plotText(title, x = x, y = top, just = c("left", "top"), fontsize = 8.5,
           fontfamily = "Arial", fontcolor = DISTGI$ink, default.units = "mm")
}

## Dual export: ragg PNG (300 dpi, subpixel text) and Cairo vector PDF (Arial embedded)
pg_render_both <- function(pdf, png, w_mm, h_mm, draw) {
  dir.create(dirname(pdf), showWarnings = FALSE, recursive = TRUE)
  dir.create(dirname(png), showWarnings = FALSE, recursive = TRUE)
  ragg::agg_png(png, width = w_mm, height = h_mm, units = "mm", res = 300, background = "white")
  tryCatch({
    pageCreate(width = w_mm, height = h_mm, default.units = "mm", showGuides = FALSE)
    draw()
  }, finally = dev.off())
  Cairo::CairoFonts(
    regular    = "Arial:style=Regular",
    bold       = "Arial:style=Bold",
    italic     = "Arial:style=Italic",
    bolditalic = "Arial:style=Bold Italic",
    symbol     = "Arial:style=Regular"
  )
  Cairo::CairoPDF(pdf, width = w_mm / 25.4, height = h_mm / 25.4, family = "Arial", bg = "white")
  tryCatch({
    pageCreate(width = w_mm, height = h_mm, default.units = "mm", showGuides = FALSE)
    draw()
  }, finally = dev.off())
  invisible(c(pdf, png))
}

## Card, text, and arrow primitives
pg_card <- function(x, y, w, h, fill = DISTGI$card, edge = DISTGI$border, lwd = 0.35) {
  plotRect(x = x, y = y, width = w, height = h, just = c("left", "top"),
           default.units = "mm", fill = fill, linecolor = edge, lwd = lwd)
}
pg_text <- function(label, x, y, size = 6, colour = DISTGI$ink, face = "plain",
                    just = c("left", "top"), parse = FALSE) {
  plotText(label, x = x, y = y, just = just, default.units = "mm", fontsize = size,
           fontfamily = "Arial", fontface = face, fontcolor = colour, parse = parse)
}
pg_arrow <- function(x0, y0, x1, y1, colour = DISTGI$gray, lwd = 0.6) {
  plotSegments(x0 = x0, y0 = y0, x1 = x1, y1 = y1, default.units = "mm",
               linecolor = colour, lwd = lwd,
               arrow = arrow(length = unit(1.4, "mm"), type = "open", angle = 26))
}

pg_source_data <- function(sheets, xlsx) {
  dir.create(dirname(xlsx), showWarnings = FALSE, recursive = TRUE)
  wb <- openxlsx2::wb_workbook()
  for (nm in names(sheets)) { wb$add_worksheet(nm); wb$add_data(sheet = nm, x = sheets[[nm]]) }
  openxlsx2::wb_save(wb, xlsx)
  invisible(xlsx)
}
