# ============================================================
# Figure export: watermark, single PNG, multi-page PDF bundle.
# No data tables are exported.
# ============================================================

WATERMARK_OWNER     <- "Johnathan R. Gochicoa"   
WATERMARK_ON_SCREEN <- FALSE         

wm_main <- function() paste0("\u00A9 ", WATERMARK_OWNER, " | Pointer Lab | not for publication")

# Draw a figure object: a ggplot, or a stacked plot from stack_plots()
draw_fig <- function(fig, vp = NULL) {
  if (inherits(fig, "ggplot")) {
    # print() skips the new page when a viewport is given, so start one explicitly
    if (is.null(vp)) print(fig) else { grid::grid.newpage(); print(fig, newpage = FALSE, vp = vp) }
  } else if (is.list(fig) && !is.null(fig$grobs)) {
    draw_stacked(fig, vp)
  } else stop("Unknown figure type")
  invisible(NULL)
}

# Tiled diagonal mark plus a footer line, drawn over the whole page
draw_watermark <- function(main, footer) {
  grid::pushViewport(grid::viewport())
  for (x in c(0.18, 0.5, 0.82)) for (y in c(0.2, 0.5, 0.8))
    grid::grid.text(main, x = x, y = y, rot = 30,
                    gp = grid::gpar(col = grDevices::adjustcolor("grey30", alpha.f = 0.16),
                                    fontsize = 16, fontface = "bold"))
  grid::grid.text(footer, x = 0.99, y = 0.008, just = c("right", "bottom"),
                  gp = grid::gpar(col = "grey35", fontsize = 7))
  grid::popViewport()
}

save_png <- function(file, fig, w, h, main, footer, dpi = 300) {
  grDevices::png(file, width = round(w * dpi), height = round(h * dpi), res = dpi, bg = "white")
  on.exit(grDevices::dev.off())
  draw_fig(fig)
  draw_watermark(main, footer)
}

# figs: list of list(fig, w, h, title). Each figure is scaled to fit a landscape page.
save_pdf <- function(file, figs, cover, skipped, main, footer) {
  grDevices::pdf(file, width = 11, height = 8.5, onefile = TRUE, bg = "white")
  on.exit(grDevices::dev.off())
  
  grid::grid.newpage()
  txt <- function(label, y, size = 12, face = "plain", col = "grey10")
    grid::grid.text(label, x = 0.08, y = y, just = "left",
                    gp = grid::gpar(fontsize = size, fontface = face, col = col))
  txt("GBM Network Dashboard: figures", 0.88, 24, "bold")
  y <- 0.80
  for (ln in cover) { txt(ln, y); y <- y - 0.042 }
  y <- y - 0.03; txt("Included", y, 13, "bold"); y <- y - 0.04
  for (f in figs) { txt(paste0("\u2022 ", f$title), y, 11); y <- y - 0.033 }
  if (length(skipped)) {
    y <- y - 0.02; txt("Not available for this gene or data", y, 13, "bold"); y <- y - 0.04
    for (s in skipped) { txt(paste0("\u2022 ", s), y, 11, col = "grey35"); y <- y - 0.033 }
  }
  txt(paste0("These figures are watermarked. Contact ", WATERMARK_OWNER,
             " before using them in any publication or presentation."), 0.07, 11, "italic", "grey25")
  draw_watermark(main, footer)
  
  for (f in figs) {
    s  <- min(10.2 / f$w, 7.4 / f$h)
    vp <- grid::viewport(width = grid::unit(f$w * s, "in"), height = grid::unit(f$h * s, "in"))
    draw_fig(f$fig, vp)            # starts a new page
    draw_watermark(main, footer)
  }
}

# A drawn legend for the heatmap's annotation tracks (the screen uses HTML chips)
plot_track_legend <- function(tracks) {
  rows <- do.call(rbind, lapply(seq_along(tracks), function(k) {
    tr <- tracks[[k]]; lv <- intersect(names(tr$cols), unique(tr$v))
    lab <- if (!is.null(tr$labels)) unname(tr$labels[lv]) else lv
    data.frame(row = k, pos = seq_along(lv), lab = lab, hex = unname(tr$cols[lv]),
               stringsAsFactors = FALSE)
  }))
  ggplot2::ggplot(rows) +
    ggplot2::geom_tile(ggplot2::aes(x = 1 + (pos - 1) * 2.4, y = -row),
                       fill = rows$hex, width = 0.22, height = 0.6) +
    ggplot2::geom_text(ggplot2::aes(x = 1.2 + (pos - 1) * 2.4, y = -row, label = lab),
                       hjust = 0, size = 3) +
    ggplot2::annotate("text", x = 0.6, y = -seq_along(tracks), label = names(tracks),
                      hjust = 1, fontface = "bold", size = 3.1) +
    ggplot2::scale_x_continuous(limits = c(-1.6, 10.6)) +
    ggplot2::theme_void() +
    ggplot2::theme(plot.margin = ggplot2::margin(4, 10, 4, 10))
}