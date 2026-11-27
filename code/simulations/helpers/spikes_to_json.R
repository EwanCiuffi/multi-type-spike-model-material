# Add the simulated spikes and branch rates of replicate <index> to truth/vars_<index>.json.
# Run from results/simulations/calibration/<type>/ by 04_run_calibration_replicate.sh.

suppressPackageStartupMessages({
  library(tracerer)
  library(rjson)
})

args <- commandArgs(trailingOnly = TRUE)
index <- as.integer(args[1])

vars_json <- fromJSON(file = paste0("truth/vars_", index, ".json"))
tracelog <- parse_beast_tracelog_file(paste0("truth/spikes_", index,".log"))
spikes <- tracelog[, grepl("^spikes", names(tracelog))]
branchRates <- tracelog[, grepl("^branchRates", names(tracelog))]

vars_json$spikes <- paste(spikes, collapse = " ")
vars_json$branchRates <- paste(branchRates, collapse = " ")

JSON_str <- toJSON(vars_json, indent = 1)
write(JSON_str, paste0("truth/vars_", index, ".json"))
