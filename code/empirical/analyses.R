# Empirical analyses (one results/empirical/<analysis>/ folder each) and a loader
# for their pooled posterior draws. Sourced by steps 06 and 08.

suppressPackageStartupMessages({
  library(tidyverse)
  library(data.table)
})

ANALYSES <- tribble(
  ~analysis,                                         ~label,                                ~group,       ~k,
  "main",                                            "Main analysis",                       "Terrain",    2,
  "sensitivity-buffer50km",                          "50 km buffer",                        "Terrain",    2,
  "sensitivity-k3",                                  "Three terrain classes",               "Terrain",    3,
  "sensitivity-noCalibrations",                      "No internal node calibrations",       "Terrain",    2,
  "sensitivity-shrinkagePrior",                      "Shrinkage prior on spike-mean ratio", "Terrain",    2,
  "sensitivity-nospikes",                            "Relaxed clock without spikes",        "Terrain",    2,
  "sensitivity-controlPermutations",                 "Permuted terrain labels",             "Control",    2,
  "sensitivity-controlPermutations-shrinkagePrior",  "Permuted labels, shrinkage prior",    "Control",    2,
  "sampling-from-prior",                             "Prior only",                          "Control",    2
)

# Analyses whose clock has the spike component switched off: their spike parameters only
# follow the prior and are not summarised.
NO_SPIKES <- "sensitivity-nospikes"

TYPES <- list(`2` = c("Low", "High"), `3` = c("Low", "Medium", "High"))

# Long draws: one row per draw x parameter x terrain type.
load_draws <- function(analysis, k) {
  path <- file.path("results/empirical", analysis, "combined.log")
  header <- names(fread(path, nrows = 0, skip = "Sample"))
  types  <- TYPES[[as.character(k)]]
  cols <- c(setNames(paste0("spikeMean.", seq_len(k)),       paste0("spike_mean|", types)),
            setNames(paste0("turnoverSPtype", seq_len(k) - 1), paste0("turnover|", types)),
            setNames(paste0("diversificationRateSP", seq_len(k) - 1), paste0("diversification|", types)))
  cols <- cols[cols %in% header]
  if (analysis %in% NO_SPIKES) cols <- cols[!startsWith(names(cols), "spike_mean|")]
  d <- fread(path, skip = "Sample", select = unname(cols))
  setnames(d, unname(cols), names(cols))
  d[, draw := .I]
  melt(d, id.vars = "draw", variable.name = "key", value.name = "value") |>
    as_tibble() |>
    separate_wider_delim(key, "|", names = c("parameter", "type")) |>
    mutate(type = factor(type, levels = types))
}

hpd <- function(x, prob = 0.95) {
  x <- sort(x); n <- length(x); m <- floor(prob * n)
  i <- which.min(x[(m + 1):n] - x[1:(n - m)])
  c(x[i], x[i + m])
}
