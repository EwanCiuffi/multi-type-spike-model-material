# Collect the prior draws and simulated tree of single-type replicate <index> into truth/vars_<index>.json;
# trees with a sampled ancestor on the root edge are rejected (no file written).
# Run from results/simulations/calibration/<type>/ by 04_run_calibration_replicate.sh.

suppressPackageStartupMessages({
  library(tracerer)
  library(ape)
  library(dplyr)
  library(stringr)
  library(rjson)
})

args <- commandArgs(trailingOnly = TRUE)
index <- as.integer(args[1])

has_root_sampled_ancestor <- function(tree) {
  # Node Ntip + 1 is the root in ape; a sampled ancestor is a zero-length tip edge from it
  root_edges <- which(tree$edge[, 1] == Ntip(tree) + 1)
  any(tree$edge[root_edges, 2] <= Ntip(tree) & tree$edge.length[root_edges] < 1e-6)
}

tracelog <- parse_beast_tracelog_file(paste0("truth/truth_", index,".log"))

tree <- read.nexus(paste0("truth/tree_", index,".trees"))

if (has_root_sampled_ancestor(tree)) {
  message(sprintf("Tree %s has a sampled ancestor on the root branch; skipped", index))
  quit()
} else {
  message(sprintf("Tree %s accepted", index))
}

SACount <- sum(tree$edge.length == 0)
treeLength <- sum(tree$edge.length)
treeHeight <- max(node.depth.edgelength(tree))

nodeHeights <- node.depth.edgelength(tree)   # distance from root to each node
tipHeights <- nodeHeights[1:Ntip(tree)]      # root-to-tip distances

# tip ages = distance from present back to each tip
tipAges <- treeHeight - tipHeights

timeTraitSet <- paste0("leaf_", seq_along(tipAges)-1, "=", tipAges) %>%
  paste(collapse = ",")

origin <- tracelog$origin

divRate <- tracelog$divRate
lambda <- paste(tracelog$lambda_0, tracelog$lambda_1, collapse = " ")
mu <- paste(tracelog$mu.1, tracelog$mu.2,collapse = " ")
samplingProportion <- paste(tracelog$samplingProportion.1, tracelog$samplingProportion.2, collapse = " ")
psi <- paste(tracelog$psi_0, tracelog$psi_1, collapse = " ")
rho <- tracelog$rho

kappa <- tracelog$kappa
siteShape <- tracelog$siteShape
clockRate <- tracelog$clockRate
clockSD <- tracelog$clockSD
ntaxa <- length(tree$tip.label)
spikeShape <-tracelog$spikeShape
spikeMean <- tracelog$spikeMean
taxonRange <- paste(seq(0, ntaxa-1), collapse = ",")
nBranches <- Nedge(tree)
nSpikes <- nBranches

changeTime <- 1.5

vars_json <- data.frame(index, tree = write.tree(tree, digits=16), treeHeight, treeLength,
                        lambda = lambda, mu = mu, psi = psi, kappa, siteShape, clockRate,
                        clockSD, samplingProportion = samplingProportion, taxonRange, changeTime,
                        nBranches, spikeShape, spikeMean = spikeMean, origin, rho = rho,
                        divRate, SACount, timeTraitSet, nSpikes)

JSON_str <- toJSON(vars_json, indent = 1)
write(JSON_str, paste0("truth/vars_", index, ".json"))
