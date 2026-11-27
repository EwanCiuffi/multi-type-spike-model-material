# BEAST 2 data/start-value configurations (passed with `beast -df`) for the main
# analysis and the terrain-based sensitivity analyses.
# Input:  data/ie_languages_terrain.csv, data/IE_MTS_calibrations_mcc.tree
# Output: code/empirical/beast/configs/*.json

suppressPackageStartupMessages({
  library(tidyverse)
  library(rjson)
  library(ape)
})

TERRAIN_CSV   <- "data/ie_languages_terrain.csv"
STARTING_TREE <- "data/IE_MTS_calibrations_mcc.tree"
CONFIG_DIR    <- "code/empirical/beast/configs"

write_config <- function(terrain_column, output_json, permute_seed = NULL, equal_start = FALSE) {
  langs <- read_csv(TERRAIN_CSV, show_col_types = FALSE)
  k <- if (grepl("_k3$", terrain_column)) 3 else 2
  states <- if (k == 2) c(low = "0", high = "1") else c(low = "0", medium = "1", high = "2")

  traits <- unname(states[langs[[terrain_column]]])
  traits[is.na(traits)] <- "?"
  if (!is.null(permute_seed)) {
    set.seed(permute_seed)
    known <- which(traits != "?")
    traits[known] <- sample(traits[known])
  }

  # Identical start values are tied by BEAST's SmartScaleOperator, so under k = 3
  # the Low and Medium diversification and turnover rates share one value. High starts
  # with lower net diversification and higher turnover than Low, against the directions
  # estimated in earlier runs.
  div_start      <- if (k == 2) c(1.5, 1.0) else c(1.5, 1.5, 1.0)
  turnover_start <- if (k == 2) c(0.49, 0.51) else c(0.49, 0.49, 0.51)

  config <- list(
    startingTree                   = write.tree(read.nexus(STARTING_TREE), digits = 16),
    startTypePriorProbs            = if (equal_start) paste(rep(1 / k, k), collapse = " ")
                                     else if (k == 2) "1.0 0.0" else "0.5 0.5 0.0",
    typeTraitSet                   = paste0(langs$ascii_name, "=", traits, collapse = ","),
    diversificationRateStartValues = paste(div_start, collapse = " "),
    turnoverStartValues            = paste(turnover_start, collapse = " "),
    migrationRateStartValues       = paste(rep(0.5, k * (k - 1)), collapse = " "),
    spikeMeanStartValues           = paste(rep(0.001, k), collapse = " "),
    spikeShapeStartValues          = paste(rep(1.0, k), collapse = " "),
    spikeIndicatorStartValues      = paste(rep(1, k), collapse = " ")
  )

  dir.create(CONFIG_DIR, showWarnings = FALSE, recursive = TRUE)
  write(toJSON(config, indent = 1), file.path(CONFIG_DIR, output_json))
  message("Wrote ", file.path(CONFIG_DIR, output_json))
}

write_config("terrain_25km_q90_k2", "config_25km_q90_k2.json")                                    # main
write_config("terrain_50km_q90_k2", "config_50km_q90_k2.json")                                    # 50 km buffer
write_config("terrain_25km_q90_k3", "config_25km_q90_k3.json")                                    # k = 3
write_config("terrain_25km_q90_k2", "config_25km_q90_k2_controlpermuted.json", permute_seed = 1)  # permuted labels
write_config("terrain_25km_q90_k2", "config_25km_q90_k2_equalStartTypeProbs.json", equal_start = TRUE)  # no calibrations
