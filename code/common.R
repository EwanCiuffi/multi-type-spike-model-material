# Shared helpers: figure style and BEAST 2 log reading.

suppressPackageStartupMessages(library(ggplot2))

FONT_FAMILY <- "sans"

WIDTH_SINGLE <- 85   # mm, one column
WIDTH_DOUBLE <- 178  # mm, full page width

TERRAIN_COLOURS <- c(Low = "#0072B2", Medium = "#009E73", High = "#D55E00")
COVERED_COLOURS <- c(`TRUE` = "#0072B2", `FALSE` = "#D55E00")
METHOD_COLOURS  <- c("Direct simulation" = "#999999", "MCMC" = "#0072B2")
INK      <- "#222222"
INK_SOFT <- "#333333"
GRID     <- "#E6E6E6"

theme_manuscript <- function(base_size = 8, legend_position = "bottom", grid_y = FALSE, grid_x = FALSE) {
  theme_classic(base_size = base_size, base_family = FONT_FAMILY) +
    theme(
      text               = element_text(colour = INK),
      axis.text          = element_text(size = base_size - 1, colour = INK_SOFT),
      axis.title         = element_text(size = base_size),
      axis.line          = element_line(colour = INK, linewidth = 0.3),
      axis.ticks         = element_line(colour = INK, linewidth = 0.3),
      axis.ticks.length  = unit(1.5, "pt"),
      panel.grid.major.y = if (grid_y) element_line(colour = GRID, linewidth = 0.25) else element_blank(),
      panel.grid.major.x = if (grid_x) element_line(colour = GRID, linewidth = 0.25) else element_blank(),
      plot.title         = element_text(size = base_size, face = "bold", hjust = 0),
      plot.subtitle      = element_text(size = base_size - 1, colour = INK_SOFT),
      plot.tag           = element_text(size = base_size + 1, face = "bold"),
      plot.tag.position  = c(0, 1),
      strip.background   = element_blank(),
      strip.text         = element_text(size = base_size, face = "bold", hjust = 0),
      legend.position    = legend_position,
      legend.title       = element_text(size = base_size - 1),
      legend.text        = element_text(size = base_size - 1),
      legend.key.size    = unit(8, "pt"),
      legend.margin      = margin(0, 0, 0, 0),
      plot.margin        = margin(4, 6, 4, 4)
    )
}

# Panel tags: (a), (b), ...
panel_tags <- function() {
  patchwork::plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")")
}

save_figure <- function(filename, plot, width, height, units = "mm", dpi = 600) {
  dir.create(dirname(filename), showWarnings = FALSE, recursive = TRUE)
  ggsave(filename, plot, width = width, height = height, units = units,
         dpi = dpi, device = ragg::agg_png, bg = "white")
  message("Wrote ", filename)
}

# Read a tab-separated BEAST 2 trace log, optionally discarding burn-in.
read_beast_log <- function(path, burnin = 0, max_state = Inf) {
  d <- read.table(path, header = TRUE, sep = "\t", comment.char = "#",
                  check.names = FALSE, fill = TRUE, stringsAsFactors = FALSE)
  d <- d[as.numeric(d[[1]]) <= max_state, , drop = FALSE]
  n <- nrow(d)
  if (burnin > 0 && n > 0) d <- d[(floor(n * burnin) + 1):n, , drop = FALSE]
  d
}
