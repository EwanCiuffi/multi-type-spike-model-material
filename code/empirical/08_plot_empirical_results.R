# Empirical result figures.
#   figures/empirical/terrain_posteriors.png   main analysis, per-type posteriors
#   figures/empirical/robustness.png           High-vs-Low contrasts across all analyses
#   figures/empirical/k3_spike_means.png       spike means under three terrain classes
# Input: results/empirical/<analysis>/combined.log, results/empirical/contrast_summary.csv

suppressPackageStartupMessages({
  library(ggdist)
  library(patchwork)
  library(scales)
})
source("code/common.R")
source("code/empirical/analyses.R")

OUT_DIR   <- "figures/empirical"
contrasts <- read_csv("results/empirical/contrast_summary.csv", show_col_types = FALSE)

PARAM_LABELS <- c(spike_mean = "Spike mean", turnover = "Turnover", diversification = "Net diversification rate")
PARAM_AXES   <- list(spike_mean = expression("Spike mean, " * italic(S)^mu), turnover = "Turnover",
                     diversification = "Net diversification rate (per kyr)")

# Median with 66% and 95% HPD intervals on the natural scale (matches the tables).
intervals <- function(d, ...) {
  d |> group_by(...) |>
    reframe(median = median(value),
            lo66 = hpd(value, 0.66)[1], hi66 = hpd(value, 0.66)[2],
            lo95 = hpd(value, 0.95)[1], hi95 = hpd(value, 0.95)[2])
}

draw_intervals <- function(iv, y, colour = INK) {
  list(
    geom_linerange(data = iv, aes(y = {{ y }}, xmin = lo95, xmax = hi95), inherit.aes = FALSE,
                   colour = colour, linewidth = 0.35, position = position_nudge(y = -0.08)),
    geom_linerange(data = iv, aes(y = {{ y }}, xmin = lo66, xmax = hi66), inherit.aes = FALSE,
                   colour = colour, linewidth = 1.1, position = position_nudge(y = -0.08)),
    geom_point(data = iv, aes(y = {{ y }}, x = median), inherit.aes = FALSE, colour = colour,
               fill = "white", shape = 21, size = 1.3, stroke = 0.5, position = position_nudge(y = -0.08))
  )
}

# 3e-4 -> 3 x 10^-4 as plotmath
label_pow10 <- function(x) {
  as.expression(lapply(x, function(v) {
    if (is.na(v)) return(NA)
    e <- floor(log10(v) + 1e-9); m <- round(v / 10^e)
    if (m == 1) bquote(10^.(e)) else bquote(.(m) %*% 10^.(e))
  }))
}

fmt_p <- function(p) ifelse(p > 0.999, "> 0.999", ifelse(p < 0.001, "< 0.001", formatC(p, format = "f", digits = 3)))

# ---- Per-type posteriors, main analysis -------------------------------------

type_panel <- function(draws, param, p_greater = NULL, log_x = FALSE) {
  d  <- filter(draws, parameter == param)
  iv <- intervals(d, type)
  p <- ggplot(d, aes(x = value, y = type, fill = type)) +
    stat_slab(height = 0.85, alpha = 0.9, normalize = "groups", colour = NA,
              density = if (log_x) "unbounded" else density_bounded(bounds = c(0, NA))) +
    draw_intervals(iv, type) +
    scale_fill_manual(values = TERRAIN_COLOURS, guide = "none") +
    scale_y_discrete(expand = expansion(add = c(0.25, 0.9))) +
    labs(x = PARAM_AXES[[param]], y = NULL) +
    theme_manuscript(grid_x = TRUE) +
    theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(),
          axis.text.y = element_text(size = 7.5, colour = INK))
  if (!is.null(p_greater))
    p <- p + annotate("text", x = Inf, y = Inf, hjust = 1, vjust = 1.3, size = 7 / .pt, colour = INK_SOFT,
                      label = paste0("P(High > Low) ", ifelse(grepl("^[<>]", fmt_p(p_greater)), "", "= "), fmt_p(p_greater)))
  if (log_x) p <- p + scale_x_log10(breaks = c(3e-5, 1e-4, 3e-4, 1e-3, 3e-3), labels = label_pow10)
  p
}

main_draws <- load_draws("main", 2)
p_main <- filter(contrasts, analysis == "main")
fig_main <- (type_panel(main_draws, "spike_mean", p_main$p_greater[p_main$parameter == "spike_mean"], log_x = TRUE) |
             type_panel(main_draws, "turnover", p_main$p_greater[p_main$parameter == "turnover"]) |
             type_panel(main_draws, "diversification", p_main$p_greater[p_main$parameter == "diversification"])) +
  panel_tags()
save_figure(file.path(OUT_DIR, "terrain_posteriors.png"), fig_main, width = WIDTH_DOUBLE, height = 55)

# ---- Robustness: High-vs-Low contrasts across analyses ------------------------

GROUP_LABELS <- c(Terrain = "Main and sensitivity analyses", Control = "Controls")
ROW_ORDER <- c("main", "sensitivity-shrinkagePrior", "sensitivity-buffer50km", "sensitivity-k3",
               "sensitivity-noCalibrations", "sensitivity-nospikes",
               "sensitivity-controlPermutations", "sensitivity-controlPermutations-shrinkagePrior",
               "sampling-from-prior")
ROW_LABELS <- ANALYSES |>
  mutate(label = case_when(analysis == "sampling-from-prior" ~ "Without lexical data",
                           analysis == "sensitivity-k3"      ~ "Three terrain classes (High vs Low)",
                           TRUE                              ~ label)) |>
  select(analysis, label, group)

contrast_draws <- pmap_dfr(ANALYSES, function(analysis, label, group, k) {
  load_draws(analysis, k) |>
    filter(type %in% c("Low", "High")) |>
    mutate(type = as.character(type)) |>
    pivot_wider(names_from = type, values_from = value) |>
    transmute(analysis, parameter, value = if_else(parameter == "spike_mean", High / Low, High - Low))
}) |>
  left_join(ROW_LABELS, by = "analysis") |>
  mutate(row   = factor(label, levels = rev(ROW_LABELS$label[match(ROW_ORDER, ROW_LABELS$analysis)])),
         group = factor(GROUP_LABELS[group], levels = GROUP_LABELS),
         main  = analysis == "main")

CONTRAST_AXES <- c(spike_mean = "Ratio, High / Low", turnover = "Difference, High − Low",
                   diversification = "Difference, High − Low\n(per thousand years)")
all_rows <- distinct(contrast_draws, row, group)

contrast_panel <- function(param, tag, show_rows) {
  d  <- filter(contrast_draws, parameter == param)
  iv <- intervals(d, row, group, main)
  ref <- if (param == "spike_mean") 1 else 0
  p <- ggplot(d, aes(x = value, y = row)) +
    geom_vline(xintercept = ref, linetype = "22", colour = INK_SOFT, linewidth = 0.3) +
    geom_blank(data = all_rows, aes(y = row), inherit.aes = FALSE) +
    stat_slab(aes(fill = main), height = 0.9, normalize = "groups", colour = NA) +
    draw_intervals(iv, row) +
    scale_fill_manual(values = c(`TRUE` = "#858585", `FALSE` = "#DEDEDE"), guide = "none") +
    facet_grid(group ~ ., scales = "free_y", space = "free_y", switch = "y") +
    labs(title = paste0("(", tag, ") ", PARAM_LABELS[[param]]), x = CONTRAST_AXES[[param]], y = NULL) +
    theme_manuscript(grid_x = TRUE) +
    theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(),
          axis.text.y = if (show_rows) element_text(size = 7, colour = INK) else element_blank(),
          strip.text.y.left = if (show_rows) element_text(angle = 90, face = "bold", size = 7, hjust = 0.5) else element_blank(),
          strip.placement = "outside", panel.spacing.y = unit(6, "pt"))
  if (param == "spike_mean") p <- p + scale_x_log10(breaks = c(0.1, 0.3, 1, 3, 10, 30), labels = label_number(drop0trailing = TRUE))
  p
}

fig_robust <- (contrast_panel("spike_mean", "a", TRUE) | contrast_panel("turnover", "b", FALSE) |
               contrast_panel("diversification", "c", FALSE)) +
  plot_layout(widths = c(1.15, 1, 1))
save_figure(file.path(OUT_DIR, "robustness.png"), fig_robust, width = WIDTH_DOUBLE, height = 95)

# ---- Three terrain classes: spike means ----------------------------------------

k3_draws <- load_draws("sensitivity-k3", 3)
fig_k3 <- type_panel(k3_draws, "spike_mean", log_x = TRUE)
save_figure(file.path(OUT_DIR, "k3_spike_means.png"), fig_k3, width = WIDTH_SINGLE, height = 55)
