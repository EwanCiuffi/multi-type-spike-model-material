# LaTeX table bodies for the supplementary material, generated from the summary
# files so that reported numbers always match the pipeline output.
# Input:  results/empirical/{contrast_summary,convergence_summary,saltation_summary}.csv,
#         results/simulations/calibration/calibration_summary.csv,
#         results/simulations/spike_direct/{moments_summary,moments_difference_summary}.csv
# Output: manuscript/tables/*.tex

suppressPackageStartupMessages(library(tidyverse))
source("code/empirical/analyses.R")

OUT_DIR <- "manuscript/tables"
dir.create(OUT_DIR, showWarnings = FALSE)

num <- function(x, digits = 3) formatC(signif(x, digits), format = "fg", digits = digits, flag = "#") |>
  str_remove("\\.$") |> str_replace("^-", "$-$")
prob <- function(p) case_when(p > 0.999 ~ "$>0.999$", p < 0.001 ~ "$<0.001$", TRUE ~ formatC(p, format = "f", digits = 3))
# rows separated by the grey rule used in every supplementary table
rows <- function(x) paste0(paste(x, collapse = " \\\\\n\\greyrule\n"), " \\\\\n")
write_body <- function(lines, file) { writeLines(lines, file.path(OUT_DIR, file)); message("Wrote ", file.path(OUT_DIR, file)) }

LATEX_LABELS <- c(
  main = "Main analysis", "sensitivity-buffer50km" = "50\\,km buffer",
  "sensitivity-k3" = "Three terrain classes", "sensitivity-noCalibrations" = "No internal node calibrations",
  "sensitivity-shrinkagePrior" = "Shrinkage prior on spike-mean ratio", "sensitivity-nospikes" = "Relaxed clock without spikes",
  "sensitivity-controlPermutations" = "Permuted terrain labels",
  "sensitivity-controlPermutations-shrinkagePrior" = "Permuted labels, shrinkage prior",
  "sampling-from-prior" = "Without lexical data")
ORDER <- names(LATEX_LABELS)

# ---- High-vs-Low contrasts --------------------------------------------------------
contrasts <- read_csv("results/empirical/contrast_summary.csv", show_col_types = FALSE) |>
  mutate(analysis = factor(analysis, ORDER),
         parameter = factor(parameter, c("spike_mean", "turnover", "diversification")),
         contrast = factor(contrast, c("High/Low", "Medium/Low", "High/Medium", "High - Low"))) |>
  arrange(analysis, parameter, contrast)

cell <- function(d, param) {
  r <- filter(d, parameter == param, contrast %in% c("High/Low", "High - Low"))
  if (nrow(r) == 0) return("--- & ---")
  sprintf("%s [%s, %s] & %s", num(r$median), num(r$hpd_lo), num(r$hpd_hi), prob(r$p_greater))
}
contrast_rows <- map_chr(ORDER, function(a) {
  d <- filter(contrasts, analysis == a)
  paste(LATEX_LABELS[[a]], cell(d, "spike_mean"), cell(d, "turnover"), cell(d, "diversification"), sep = " & ")
})
write_body(rows(contrast_rows), "contrasts.tex")

k3 <- filter(contrasts, analysis == "sensitivity-k3", parameter == "spike_mean")
write_body(rows(sprintf("%s & %s [%s, %s] & %s", k3$contrast, num(k3$median), num(k3$hpd_lo), num(k3$hpd_hi), prob(k3$p_greater))),
           "k3_ratios.tex")

# ---- Proportion of distance due to spikes -------------------------------------------
saltation <- read_csv("results/empirical/saltation_summary.csv", show_col_types = FALSE) |>
  mutate(analysis = factor(analysis, ORDER)) |> arrange(analysis)
saltation_cell <- function(d, comp) {
  r <- filter(d, component == comp)
  if (nrow(r) == 0) return("---")
  sprintf("%s [%s, %s]", num(r$median, 2), num(r$hpd_lo, 2), num(r$hpd_hi, 2))
}
saltation_rows <- map_chr(intersect(ORDER, as.character(saltation$analysis)), function(a) {
  d <- filter(saltation, analysis == a)
  paste(LATEX_LABELS[[a]], saltation_cell(d, "Total"), saltation_cell(d, "Low"), saltation_cell(d, "High"), sep = " & ")
})
write_body(rows(saltation_rows), "saltation.tex")

# ---- Convergence ------------------------------------------------------------------
convergence <- read_csv("results/empirical/convergence_summary.csv", show_col_types = FALSE) |>
  mutate(analysis = factor(analysis, ORDER)) |> arrange(analysis)
write_body(rows(sprintf("%s & %d & %s & %d & %.3f & %s",
                        LATEX_LABELS[as.character(convergence$analysis)], convergence$chains_used,
                        formatC(convergence$samples_used, format = "d", big.mark = "{,}"), convergence$parameters,
                        convergence$max_r_hat, formatC(round(convergence$min_ess), format = "d", big.mark = "{,}"))),
           "convergence.tex")

# ---- Calibration study ------------------------------------------------------------
param_tex <- function(model, parameter, element) {
  sub <- if (model == "single-type") c("1", "2") else c("0", "1")
  base <- switch(parameter,
    divRate = "Net diversification rate $d$",
    mu = sprintf("Death rate $\\mu_{%s}$", sub[element]),
    samplingProportion = sprintf("Sampling proportion $s_{%s}$", sub[element]),
    migrationRate = sprintf("Migration rate $m_{%s}$", c("01", "10")[element]),
    spikeMean = if (model == "single-type") "Spike mean $S^\\mu$" else sprintf("Spike mean $S^\\mu_{%s}$", sub[element]),
    spikeShape = if (model == "single-type") "Spike shape $S^\\alpha$" else sprintf("Spike shape $S^\\alpha_{%s}$", sub[element]),
    clockRate = "Relaxed clock mean $\\omega$", clockSD = "Relaxed clock SD $\\sigma_r$",
    kappa = "HKY $\\kappa$", siteShape = "Site-rate shape $\\alpha$",
    tree.height = "Tree height", tree.treeLength = "Tree length")
  base
}
PARAM_ORDER <- c("divRate", "mu", "samplingProportion", "migrationRate", "spikeMean", "spikeShape",
                 "clockRate", "clockSD", "kappa", "siteShape", "tree.height", "tree.treeLength")
calibration <- read_csv("results/simulations/calibration/calibration_summary.csv", show_col_types = FALSE) |>
  mutate(parameter = factor(parameter, PARAM_ORDER), model = factor(model, c("single-type", "multi-type"))) |>
  arrange(model, parameter, element)
cal_rows <- pmap_chr(calibration, function(model, parameter, element, label, replicates, coverage_95, rmse, bias) {
  sprintf("%s & %s & %.0f\\%% & %s & %s", if (model == "single-type") "Single-type" else "Multi-type",
          param_tex(as.character(model), as.character(parameter), element), 100 * coverage_95, num(rmse, 2), num(bias, 2))
})
write_body(rows(cal_rows), "calibration_summary.tex")

# ---- Spike moments (direct simulation vs MCMC) -------------------------------------
moments <- read_csv("results/simulations/spike_direct/moments_summary.csv", show_col_types = FALSE)
differences <- read_csv("results/simulations/spike_direct/moments_difference_summary.csv", show_col_types = FALSE)
interval <- function(d) sprintf("%s [%s, %s]", num(d$estimate, 2), num(d$lower, 2), num(d$upper, 2))
moment_rows <- unlist(map(sort(unique(moments$type)), function(t) {
  m <- filter(moments, type == t)
  d <- filter(differences, type == t)
  c(sprintf("%s & %s & %.3f & %.3f & %.1f", t,
            recode(m$method, exact = "Direct simulation", sampled = "Implementation"),
            m$mean, m$variance, m$percent_zero),
    sprintf("%s & Difference & %s & %s & %s", t,
            interval(filter(d, quantity == "mean")), interval(filter(d, quantity == "variance")),
            interval(filter(d, quantity == "percent_zero"))))
}))
write_body(rows(moment_rows), "spike_moments.tex")
