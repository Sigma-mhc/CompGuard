# Standalone publication theme and cross-platform export helper for CompGuard figures
suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(scales)
  library(patchwork)
  library(ggrepel)
})

theme_pub <- function(base_size = 9.0) {
  theme_classic(base_size = base_size, base_family = "Arial") +
    theme(
      text              = element_text(color = "#1E293B", family = "Arial"),
      axis.text         = element_text(color = "#334155", size = base_size - 0.5),
      axis.title        = element_text(color = "#0F172A", size = base_size + 0.3, face = "bold"),
      axis.line         = element_line(color = "#475569", linewidth = 0.38),
      axis.ticks        = element_line(color = "#475569", linewidth = 0.35),
      plot.title        = element_text(color = "#0F172A", size = base_size + 1.2, face = "bold", hjust = 0, margin = margin(b = 2.5)),
      plot.subtitle     = element_text(color = "#64748B", size = base_size - 0.7, hjust = 0, margin = margin(b = 5)),
      strip.background  = element_blank(),
      strip.text        = element_text(color = "#0F172A", face = "bold", size = base_size - 0.4, margin = margin(b = 4, t = 2)),
      legend.title      = element_text(color = "#0F172A", face = "bold", size = base_size - 0.5),
      legend.text       = element_text(color = "#334155", size = base_size - 0.9),
      legend.background = element_blank(),
      legend.key        = element_blank(),
      panel.grid.major  = element_blank(),
      panel.grid.minor  = element_blank(),
      plot.margin       = margin(6, 8, 6, 8)
    )
}

save_pub_figure <- function(plot_obj, name, width, height, out_dir = ".") {
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  pdf_path <- file.path(out_dir, paste0(name, ".pdf"))
  png_path <- file.path(out_dir, paste0(name, ".png"))
  tmp_pdf  <- tempfile(pattern = paste0(name, "_"), fileext = ".pdf")
  tmp_png  <- tempfile(pattern = paste0(name, "_"), fileext = ".png")
  if (Sys.info()[["sysname"]] == "Darwin") {
    grDevices::quartz(type = "pdf", file = tmp_pdf, width = width, height = height, bg = "white")
  } else {
    grDevices::cairo_pdf(file = tmp_pdf, width = width, height = height, bg = "white")
  }
  print(plot_obj)
  grDevices::dev.off()
  png_dev <- if (requireNamespace("ragg", quietly = TRUE)) ragg::agg_png else "png"
  ggsave(tmp_png, plot_obj, width = width, height = height, dpi = 300, device = png_dev, bg = "white")
  ok1 <- file.copy(tmp_pdf, pdf_path, overwrite = TRUE)
  ok2 <- file.copy(tmp_png, png_path, overwrite = TRUE)
  unlink(c(tmp_pdf, tmp_png))
  if (!ok1 || !ok2) stop(sprintf("Failed to copy rendered files for %s", name))
  message(sprintf("Saved %s and %s (%.1f x %.1f in)", pdf_path, png_path, width, height))
}
