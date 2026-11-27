# Add the simulated alignment of replicate <index> to truth/vars_<index>.json.
# Run from results/simulations/calibration/<type>/ by 04_run_calibration_replicate.sh.

suppressPackageStartupMessages({
  library(rjson)
})

args <- commandArgs(trailingOnly = TRUE)
index <- as.integer(args[1])

vars_json <- fromJSON(file = paste0("truth/vars_", index, ".json"))

seqFile = paste0("truth/alignment_", index,".xml")
xml = readLines(seqFile)
xml = gsub('"', "'", xml)

# Simulated sequences (second half of the XML entries)
sequences = xml[grep("<sequence id", xml)]
sequences = sequences[grep("taxon[=]'", sequences)]
sequences = sequences[ (length(sequences)/2 + 1) : length(sequences)]
sequences = gsub("id[=].+spec", "spec", sequences)

str = paste(sequences, collapse="\n")
vars_json[["seq-data"]] = str

JSON_str <- toJSON(vars_json, indent = 1)
write(JSON_str, paste0("truth/vars_", index, ".json"))
