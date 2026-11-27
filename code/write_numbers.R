# LaTeX macros for the results quoted in the text of the manuscript and
# supplement, generated from the pipeline outputs so that the prose always
# matches the results. Fixed quantities (data counts, priors, MCMC settings)
# are written directly in the text.
# Input:  results/empirical/{contrast_summary,posterior_summary,saltation_summary,convergence_summary}.csv,
#         results/empirical/<analysis>/convergence_diagnostics.csv,
#         results/simulations/calibration/{calibration,spike_recovery}_summary.csv,
# Output: manuscript/tables/numbers.tex

suppressPackageStartupMessages(library(tidyverse))

OUT_FILE <- "manuscript/tables/numbers.tex"

# ---- Formatting --------------------------------------------------------------------
# Estimates and interval bounds: three significant figures (as in the supplement tables).
fmt_sig3  <- function(x) formatC(signif(x, 3), format = "fg", digits = 3, flag = "#") |> str_replace("^-", "\\\\ensuremath{-}")
fmt_ratio <- fmt_sig3
fmt_rate  <- fmt_sig3
fmt_prop  <- function(x) formatC(signif(x, 2), format = "fg", digits = 2, flag = "#") |> str_remove("\\.$")
fmt_int   <- function(x) formatC(round(x), format = "d", big.mark = "{,}")

# P(High > Low) with its relation, for use after "P(...)" in maths mode
fmt_p <- function(p) case_when(p > 0.999 ~ "> 0.999", p < 0.001 ~ "< 0.001",
                               TRUE ~ sprintf("= %.3f", p))
fmt_p_value <- function(p) str_remove(fmt_p(p), "^[=<>] ")

# Interval helper formatted as [a, b]
range_hpd   <- function(lo, hi, fmt_fn) sprintf("[%s, %s]", fmt_fn(lo), fmt_fn(hi))
range_ratio <- function(lo, hi) range_hpd(lo, hi, fmt_ratio)
range_rate  <- function(lo, hi) range_hpd(lo, hi, fmt_rate)
range_prop  <- function(lo, hi) range_hpd(lo, hi, fmt_prop)

# x times 10^e, each value with its own exponent
sci1 <- function(x) { e <- floor(log10(x)); sprintf("%s \\times 10^{%d}", formatC(signif(x / 10^e, 2), format = "fg", digits = 2, flag = "#") |> str_remove("\\.$"), e) }
sci_pair <- function(med, lo, hi) {
  list(median = sprintf("\\(%s\\)", sci1(med)),
       hpd    = sprintf("\\([%s, %s]\\)", sci1(lo), sci1(hi)))
}

macros <- character()
def <- function(name, value) macros[[name]] <<- as.character(value)

convergence <- read_csv("results/empirical/convergence_summary.csv", show_col_types = FALSE)
def("minChainsUsed", min(convergence$chains_used))

# Length of the chains used, from their post-burn-in sample counts
LOG_EVERY <- 20000; BURNIN <- 0.1
chain_steps <- map_dfr(list.dirs("results/empirical", recursive = FALSE), function(dir) {
  f <- file.path(dir, "chain_status.csv")
  if (file.exists(f)) read_csv(f, show_col_types = FALSE) else NULL
}) |> filter(usable) |> mutate(steps = post_burnin_samples * LOG_EVERY / (1 - BURNIN))
sci_steps <- function(x) { e <- floor(log10(x)); sprintf("\\(%.1f \\times 10^{%d}\\)", x / 10^e, e) }
def("chainStepsMin", sci_steps(min(chain_steps$steps)))
def("chainStepsMax", sci_steps(max(chain_steps$steps)))

# ---- Simulation studies --------------------------------------------------------------
calibration <- read_csv("results/simulations/calibration/calibration_summary.csv", show_col_types = FALSE)
def("calCoverageMin", sprintf("%.0f\\%%", 100 * min(calibration$coverage_95)))
def("calCoverageMax", sprintf("%.0f\\%%", 100 * max(calibration$coverage_95)))

# Recovery of spike means and shapes: ranges over the single-type and both multi-type parameters
spike_recovery <- read_csv("results/simulations/calibration/spike_recovery_summary.csv", show_col_types = FALSE)
fmt_r   <- function(x) sprintf("%.2f", x)
fmt_pct <- function(x) sprintf("%.0f\\%%", 100 * x)
for (par in c("spikeMean", "spikeShape")) {
  d <- filter(spike_recovery, parameter == par)
  tag <- if (par == "spikeMean") "SpikeMean" else "SpikeShape"
  def(paste0("cal", tag, "CorMin"),   fmt_r(min(d$correlation)))
  def(paste0("cal", tag, "CorMax"),   fmt_r(max(d$correlation)))
  def(paste0("cal", tag, "WidthMin"), sprintf("%.0f", 100 * min(d$relative_hpd_width)))  # range written "18--29\\%"
  def(paste0("cal", tag, "WidthMax"), fmt_pct(max(d$relative_hpd_width)))
}

direct_moments <- read_csv("results/simulations/spike_direct/moments_summary.csv", show_col_types = FALSE) |>
  filter(method == "exact")
direct_diff <- read_csv("results/simulations/spike_direct/moments_difference_summary.csv", show_col_types = FALSE)
direct_rel <- function(q, col) {
  d <- filter(direct_diff, quantity == q)
  100 * d[[col]] / direct_moments[[q]][match(d$type, direct_moments$type)]
}
def("directMeanRelMax", sprintf("%.1f\\%%", max(abs(direct_rel("mean", "estimate")))))
def("directVarRelMax", sprintf("%.1f\\%%", max(abs(direct_rel("variance", "estimate")))))
def("directVarRelIntervalMax", sprintf("%.0f\\%%", max(abs(direct_rel("variance", "lower")), abs(direct_rel("variance", "upper")))))
def("directZeroMax", sprintf("%.2f", max(abs(filter(direct_diff, quantity == "percent_zero")$estimate))))

# ---- Empirical posteriors ------------------------------------------------------------
posterior <- read_csv("results/empirical/posterior_summary.csv", show_col_types = FALSE)
contrasts <- read_csv("results/empirical/contrast_summary.csv", show_col_types = FALSE)
post <- function(a, par, type) filter(posterior, analysis == a, parameter == par, type == !!type)
con  <- function(a, par, contrast = NULL) {
  r <- filter(contrasts, analysis == a, parameter == par)
  if (is.null(contrast)) r <- filter(r, contrast %in% c("High/Low", "High - Low")) else r <- filter(r, contrast == !!contrast)
  r
}

for (type in c("High", "Low")) {
  s <- post("main", "spike_mean", type); sp <- sci_pair(s$median, s$hpd_lo, s$hpd_hi)
  def(paste0("mainSpike", type), sp$median); def(paste0("mainSpike", type, "HPD"), sp$hpd)
  t <- post("main", "turnover", type)
  def(paste0("mainTurnover", type), fmt_rate(t$median)); def(paste0("mainTurnover", type, "HPD"), range_rate(t$hpd_lo, t$hpd_hi))
  d <- post("main", "diversification", type)
  def(paste0("mainDiv", type), fmt_rate(d$median))
}

ratio_macros <- function(prefix, a, par = "spike_mean", contrast = NULL) {
  r <- con(a, par, contrast)
  def(prefix, fmt_ratio(r$median))
  def(paste0(prefix, "HPD"), range_ratio(r$hpd_lo, r$hpd_hi))
  def(paste0(prefix, "P"), fmt_p(r$p_greater))
  def(paste0(prefix, "PValue"), fmt_p_value(r$p_greater))
}
diff_macros <- function(prefix, a, par) {
  r <- con(a, par)
  def(prefix, fmt_rate(r$median))
  def(paste0(prefix, "HPD"), range_rate(r$hpd_lo, r$hpd_hi))
  def(paste0(prefix, "P"), fmt_p(r$p_greater))
  def(paste0(prefix, "PValue"), fmt_p_value(r$p_greater))
}

ratio_macros("mainRatio", "main")
NUMBER_WORDS <- c("one", "two", "three", "four", "five", "six", "seven", "eight", "nine", "ten",
                  "eleven", "twelve", "thirteen", "fourteen", "fifteen", "sixteen", "seventeen",
                  "eighteen", "nineteen", "twenty")
def("mainRatioWords", NUMBER_WORDS[round(con("main", "spike_mean")$median)])
diff_macros("mainTurnoverDiff", "main", "turnover")
diff_macros("mainDivDiff", "main", "diversification")
ratio_macros("kthreeMedLow", "sensitivity-k3", contrast = "Medium/Low")
ratio_macros("kthreeHighMed", "sensitivity-k3", contrast = "High/Medium")
ratio_macros("shrinkRatio", "sensitivity-shrinkagePrior")
ratio_macros("permRatio", "sensitivity-controlPermutations")
ratio_macros("permShrinkRatio", "sensitivity-controlPermutations-shrinkagePrior")
ratio_macros("priorRatio", "sampling-from-prior")
diff_macros("priorDivDiff", "sampling-from-prior", "diversification")
diff_macros("priorTurnoverDiff", "sampling-from-prior", "turnover")
diff_macros("permTurnoverDiff", "sensitivity-controlPermutations", "turnover")
diff_macros("permDivDiff", "sensitivity-controlPermutations", "diversification")
diff_macros("noSpikesTurnoverDiff", "sensitivity-nospikes", "turnover")
diff_macros("kthreeDivDiff", "sensitivity-k3", "diversification")

# Ranges over the analyses with the observed terrain classes and independent spike-mean priors
TERRAIN <- c("main", "sensitivity-buffer50km", "sensitivity-k3", "sensitivity-noCalibrations")
WHERE <- c(main = "in the main analysis", "sensitivity-buffer50km" = "with a 50-km buffer",
           "sensitivity-k3" = "for the High and Low classes of the three-class analysis",
           "sensitivity-noCalibrations" = "without the internal node calibrations")
ratios <- map_dfr(TERRAIN, con, par = "spike_mean")
def("ratioMin", fmt_ratio(min(ratios$median))); def("ratioMinWhere", WHERE[[ratios$analysis[which.min(ratios$median)]]])
def("ratioMax", fmt_ratio(max(ratios$median))); def("ratioMaxWhere", WHERE[[ratios$analysis[which.max(ratios$median)]]])
def("ratioPAll", if (min(ratios$p_greater) > 0.999) "exceeded 0.999" else sprintf("was at least %.2f", min(ratios$p_greater)))

# Branching-process contrasts over the same analyses plus the shrinkage prior and the model without spikes
BRANCHING <- c(TERRAIN, "sensitivity-shrinkagePrior", "sensitivity-nospikes")
turnover <- map_dfr(BRANCHING, con, par = "turnover")
def("turnoverPMax", fmt_p_value(max(turnover$p_greater)))
div <- map_dfr(BRANCHING, con, par = "diversification")
def("divPMin", fmt_p_value(min(div$p_greater))); def("divPMax", fmt_p_value(max(div$p_greater)))
def("divSign", if (all(div$median > 0)) "positive in every analysis" else if (all(div$median < 0))
  "negative in every analysis" else "of varying sign across analyses")

# ---- Proportion of distance due to spikes ----------------------------------------------
saltation <- read_csv("results/empirical/saltation_summary.csv", show_col_types = FALSE) |> filter(component == "Total")
for (a in c("main", "sampling-from-prior")) {
  r <- filter(saltation, analysis == a)
  prefix <- if (a == "main") "saltMain" else "saltPrior"
  def(prefix, fmt_prop(r$median)); def(paste0(prefix, "HPD"), range_prop(r$hpd_lo, r$hpd_hi))
}
def("saltMin", fmt_prop(min(saltation$median))); def("saltMax", fmt_prop(max(saltation$median)))

# ---- Convergence diagnostics of individual parameters -----------------------------------
diagnostics <- map_dfr(list.dirs("results/empirical", recursive = FALSE), function(dir) {
  f <- file.path(dir, "convergence_diagnostics.csv")
  if (!file.exists(f)) return(NULL)
  read_csv(f, show_col_types = FALSE) |> mutate(analysis = basename(dir))
})
RHAT_THRESHOLD <- 1.05

# The text names the covarion switching rate as the only parameter above the R-hat threshold
stopifnot(all(filter(diagnostics, !str_detect(parameter, "^bcov_s"))$r_hat < RHAT_THRESHOLD),
          all(diagnostics$ess_combined > 200))

# Covarion switching rate without lexical data
bcov <- filter(diagnostics, str_detect(parameter, "^bcov_s"))
prior_bcov <- filter(bcov, analysis == "sampling-from-prior")
def("bcovPriorRhat", sprintf("%.2f", prior_bcov$r_hat))
def("bcovPriorESS", fmt_int(prior_bcov$ess_combined))
def("bcovDataRhatMax", sprintf("%.3f", max(filter(bcov, analysis != "sampling-from-prior")$r_hat)))

# ---- Write -------------------------------------------------------------------------------
stopifnot(all(str_detect(names(macros), "^[A-Za-z]+$")))
lines <- c("% Generated by code/write_numbers.R; do not edit by hand.",
           sprintf("\\newcommand{\\%s}{%s}", paste0("res", str_to_upper(str_sub(names(macros), 1, 1)), str_sub(names(macros), 2)), macros))
dir.create(dirname(OUT_FILE), showWarnings = FALSE)
writeLines(lines, OUT_FILE)
message("Wrote ", OUT_FILE, " (", length(macros), " macros)")
