# Calibration study: coverage of HPD intervals and true-versus-estimated values
# for every parameter of the single-type (skyline) and multi-type models.
# Input:  results/simulations/calibration/<type>/{truth,inference}/ (or the cached
#         parsed_sims_cache.rds written on first run)
# Output: figures/simulations/calibration_spike_parameters.png   (supplement)
#         figures/simulations/calibration_<type>_{coverage,estimates}.png
#         results/simulations/calibration/calibration_summary.csv
#         results/simulations/calibration/spike_recovery_summary.csv

suppressPackageStartupMessages({
  library(tidyverse)
  library(rjson)
  library(coda)
  library(patchwork)
})
source("code/common.R")

IN_ROOT      <- "results/simulations/calibration"
BURNIN       <- 0.10
MIN_SAMPLES  <- 4500   # post-burn-in samples a replicate needs
MAX_REPS     <- 100    # replicates used per parameter
HPD_WIDTHS   <- seq(0.05, 0.95, by = 0.05)
TOL          <- 1e-8

# Trace column, truth field, and one plotmath label per element (subscripts index
# epochs in the single-type model and types in the multi-type model).
PARAMS <- list(
  `single-type` = tribble(
    ~trace,              ~truth,               ~labels,
    "divRate",           "divRate",            list("Net~diversification~rate~italic(d)"),
    "mu",                "mu",                 list("Death~rate~mu[1]", "Death~rate~mu[2]"),
    "samplingProportion","samplingProportion", list("Sampling~proportion~italic(s)[1]", "Sampling~proportion~italic(s)[2]"),
    "spikeMean",         "spikeMean",          list("Spike~mean~italic(S)^mu"),
    "spikeShape",        "spikeShape",         list("Spike~shape~italic(S)^alpha"),
    "clockRate",         "clockRate",          list("Clock~rate~omega"),
    "clockSD",           "clockSD",            list("Clock~SD~sigma[r]"),
    "kappa",             "kappa",              list("HKY~kappa"),
    "siteShape",         "siteShape",          list("Site~rate~shape~alpha"),
    "tree.height",       "treeHeight",         list("Tree~height"),
    "tree.treeLength",   "treeLength",         list("Tree~length")),
  `multi-type` = tribble(
    ~trace,              ~truth,               ~labels,
    "divRate",           "divRate",            list("Net~diversification~rate~italic(d)"),
    "mu",                "mu",                 list("Death~rate~mu[0]", "Death~rate~mu[1]"),
    "samplingProportion","samplingProportion", list("Sampling~proportion~italic(s)[0]", "Sampling~proportion~italic(s)[1]"),
    "migrationRate",     "migrationRate",      list("Migration~rate~italic(m)['01']", "Migration~rate~italic(m)['10']"),
    "spikeMean",         "spikeMean",          list("Spike~mean~italic(S)[0]^mu", "Spike~mean~italic(S)[1]^mu"),
    "spikeShape",        "spikeShape",         list("Spike~shape~italic(S)[0]^alpha", "Spike~shape~italic(S)[1]^alpha"),
    "clockRate",         "clockRate",          list("Clock~rate~omega"),
    "clockSD",           "clockSD",            list("Clock~SD~sigma[r]"),
    "kappa",             "kappa",              list("HKY~kappa"),
    "siteShape",         "siteShape",          list("Site~rate~shape~alpha"),
    "tree.height",       "treeHeight",         list("Tree~height"),
    "tree.treeLength",   "treeLength",         list("Tree~length"))
)

load_replicates <- function(type) {
  cache <- file.path(IN_ROOT, type, "parsed_sims_cache.rds")
  if (file.exists(cache)) return(readRDS(cache))
  logs <- list.files(file.path(IN_ROOT, type, "inference"), "^inference_\\d+\\.log$", full.names = TRUE)
  sims <- map(logs, function(log) {
    i <- as.integer(str_extract(basename(log), "\\d+"))
    truth <- file.path(IN_ROOT, type, "truth", paste0("vars_", i, ".json"))
    if (!file.exists(truth)) return(NULL)
    list(sim_id = i, truth = fromJSON(file = truth), tracelog = read_beast_log(log))
  }) |> compact()
  saveRDS(sims, cache)
  sims
}

# One row per replicate x parameter element: truth, posterior median, 95% HPD and
# coverage indicators at each HPD width.
summarise_replicates <- function(type) {
  sims <- load_replicates(type)
  out <- pmap_dfr(PARAMS[[type]], function(trace, truth, labels) {
    map_dfr(seq_along(labels), function(j) {
      rows <- list()
      for (sim in sims) {
        if (length(rows) >= MAX_REPS) break
        true_vals <- sim$truth[[truth]]
        true_vals <- if (is.character(true_vals)) as.numeric(strsplit(true_vals, " ")[[1]]) else as.numeric(true_vals)
        col <- if (length(labels) == 1) trace else paste0(trace, ".", j)
        x <- sim$tracelog[[col]]
        if (is.null(x) || length(true_vals) < j) next
        x <- as.mcmc(x[(floor(length(x) * BURNIN) + 1):length(x)])
        if (length(x) < MIN_SAMPLES) next
        hpds <- map(HPD_WIDTHS, ~ HPDinterval(x, prob = .x))
        inside <- map_lgl(hpds, ~ true_vals[j] >= .x[1] - TOL && true_vals[j] <= .x[2] + TOL)
        rows[[length(rows) + 1]] <- tibble(
          sim_id = sim$sim_id, true = true_vals[j], median = median(x),
          lo = last(hpds)[1], hi = last(hpds)[2], covered = last(inside),
          coverage = list(tibble(width = HPD_WIDTHS, covered = inside)))
      }
      bind_rows(rows) |> mutate(model = type, parameter = trace, element = j, label = labels[[j]])
    })
  })
  rm(sims); gc()
  out
}

reps <- map_dfr(names(PARAMS), summarise_replicates)

summary <- reps |>
  group_by(model, parameter, element, label) |>
  summarise(replicates = n(), coverage_95 = mean(covered), rmse = sqrt(mean((median - true)^2)),
            bias = mean(median - true), .groups = "drop")
write_csv(summary, file.path(IN_ROOT, "calibration_summary.csv"))

# Recovery of the spike parameters: correlation of posterior median with the true value,
# and width of the 95% HPD interval relative to the central 95% interval of the prior
# (spike mean LogNormal(mean 0.05, sigma_log 0.5); spike shape LogNormal(mean 2, sigma_log 0.5)
# truncated to [0.2, 10]; both models use these priors, see the supplement prior tables).
prior_width_lognormal <- function(mean, sdlog, lower = 0, upper = Inf) {
  meanlog <- log(mean) - sdlog^2 / 2
  p <- plnorm(c(lower, upper), meanlog, sdlog)
  diff(qlnorm(p[1] + c(0.025, 0.975) * diff(p), meanlog, sdlog))
}
PRIOR_WIDTH <- c(spikeMean  = prior_width_lognormal(0.05, 0.5),
                 spikeShape = prior_width_lognormal(2.0, 0.5, lower = 0.2, upper = 10))
spike_recovery <- reps |>
  filter(parameter %in% names(PRIOR_WIDTH)) |>
  group_by(model, parameter, element) |>
  summarise(replicates = n(), correlation = cor(true, median),
            relative_hpd_width = median((hi - lo) / PRIOR_WIDTH[parameter[1]]), .groups = "drop")
write_csv(spike_recovery, file.path(IN_ROOT, "spike_recovery_summary.csv"))
print(spike_recovery)
print(summary, n = Inf)

# ---- Plots ---------------------------------------------------------------------

estimate_plot <- function(d) {
  ggplot(d, aes(true, median)) +
    geom_abline(linetype = "22", colour = INK_SOFT, linewidth = 0.3) +
    geom_linerange(aes(ymin = lo, ymax = hi, colour = covered), linewidth = 0.25, alpha = 0.7) +
    geom_point(aes(colour = covered), size = 0.7) +
    scale_colour_manual(values = COVERED_COLOURS, labels = c(`TRUE` = "95% HPD contains truth", `FALSE` = "95% HPD misses truth"),
                        name = NULL, breaks = c("TRUE", "FALSE")) +
    facet_wrap(~label, scales = "free", labeller = label_parsed) +
    labs(x = "True value", y = "Posterior median and 95% HPD") +
    theme_manuscript()
}

coverage_plot <- function(d) {
  cov <- d |> unnest(coverage, names_sep = "_") |>
    group_by(label, width = coverage_width) |>
    summarise(n = n(), coverage = mean(coverage_covered), .groups = "drop") |>
    mutate(lo = qbinom(0.025, n, width) / n, hi = qbinom(0.975, n, width) / n)
  ggplot(cov, aes(width, coverage)) +
    geom_ribbon(aes(ymin = lo, ymax = hi), fill = "#DCE6EE") +
    geom_abline(linetype = "22", colour = INK_SOFT, linewidth = 0.3) +
    geom_point(size = 0.6, colour = INK) +
    facet_wrap(~label, labeller = label_parsed) +
    scale_x_continuous(labels = scales::label_percent(), breaks = c(0, 0.5, 1), limits = c(0, 1)) +
    scale_y_continuous(labels = scales::label_percent(), breaks = c(0, 0.5, 1), limits = c(0, 1)) +
    labs(x = "Nominal HPD probability", y = "Coverage") +
    theme_manuscript()
}


for (type in names(PARAMS)) {
  d <- filter(reps, model == type) |> mutate(label = fct_inorder(label))
  n_panels <- n_distinct(d$label)
  h <- 42 * ceiling(n_panels / 4) + 15
  save_figure(sprintf("figures/simulations/calibration_%s_estimates.png", type),
              estimate_plot(d) + facet_wrap(~label, scales = "free", labeller = label_parsed, ncol = 4),
              width = WIDTH_DOUBLE, height = h)
  save_figure(sprintf("figures/simulations/calibration_%s_coverage.png", type),
              coverage_plot(d) + facet_wrap(~label, labeller = label_parsed, ncol = 4, axes = "all") +
                theme(panel.spacing.x = unit(5, "mm")),
              width = WIDTH_DOUBLE, height = h)
}

# Spike parameters of both models in one figure.
spike_panel <- function(model_, param, j, title) {
  d <- filter(reps, model == model_, parameter == param, element == j)
  s <- filter(summary, model == model_, label == d$label[1])
  estimate_plot(d) + facet_null() +
    annotate("text", x = -Inf, y = Inf, hjust = -0.1, vjust = 1.4, size = 6.5 / .pt, colour = INK_SOFT,
             label = sprintf("Coverage %.0f%%", 100 * s$coverage_95)) +
    labs(title = parse(text = title)[[1]], x = "True value", y = "Posterior estimate")
}

fig_main <- (
  spike_panel("single-type", "spikeMean", 1, "'Single-type spike mean'~italic(S)^mu") |
    spike_panel("multi-type",  "spikeMean", 1, "'Multi-type spike mean'~italic(S)[0]^mu") |
    spike_panel("multi-type",  "spikeMean", 2, "'Multi-type spike mean'~italic(S)[1]^mu")
) / (
  spike_panel("single-type", "spikeShape", 1, "'Single-type spike shape'~italic(S)^alpha") |
    spike_panel("multi-type",  "spikeShape", 1, "'Multi-type spike shape'~italic(S)[0]^alpha") |
    spike_panel("multi-type",  "spikeShape", 2, "'Multi-type spike shape'~italic(S)[1]^alpha")
) +
  plot_layout(guides = "collect") + panel_tags() & theme(legend.position = "bottom")

save_figure("figures/simulations/calibration_spike_parameters.png", fig_main, width = WIDTH_DOUBLE, height = 118)
