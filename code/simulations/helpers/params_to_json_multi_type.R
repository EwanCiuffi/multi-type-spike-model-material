# Collect the prior draws and simulated tree of multi-type replicate <index> into truth/vars_<index>.json;
# trees with a sampled ancestor on the root edge are rejected (no file written).
# Run from results/simulations/calibration/<type>/ by 04_run_calibration_replicate.sh.

suppressPackageStartupMessages({
  library(tracerer)
  library(ape)
  library(treeio)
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

multitype_tree <- treeio::read.beast(paste0("truth/tree_", index,".trees"))

timeTraitSet <- paste0("leaf_", seq_along(tipAges)-1, "=", tipAges) %>%
  paste(collapse = ",")

origin <- tracelog$origin

divRate <- tracelog$divRate
lambda_0 <- tracelog$lambda_0 
lambda_1 <- tracelog$lambda_1 
mu_0 <- tracelog$mu_0
mu_1 <- tracelog$mu_1
samplingProportion_0 <- tracelog$samplingProportion_0 
samplingProportion_1 <- tracelog$samplingProportion_1 
psi_0 <- (samplingProportion_0 * mu_0)/(1 - samplingProportion_0)
psi_1 <- (samplingProportion_1 * mu_1)/(1 - samplingProportion_1)
rho_0 <- tracelog$rho_0
rho_1 <- tracelog$rho_1
mig_01 <- tracelog$mig_01
mig_10 <- tracelog$mig_10

kappa <- tracelog$kappa
siteShape <- tracelog$siteShape
clockRate <- tracelog$clockRate
clockSD <- tracelog$clockSD
ntaxa <- length(tree$tip.label)
spikeShape_0 <-tracelog$spikeShape_0
spikeShape_1 <-tracelog$spikeShape_1
spikeMean_0 <- tracelog$spikeMean_0
spikeMean_1 <- tracelog$spikeMean_1
taxonRange <- paste(seq(0, ntaxa-1), collapse = ",")
nBranches <- Nedge(tree)
nTypes = 2
nSpikes <- nTypes * nBranches

migrationRate <- paste(tracelog$mig_01, tracelog$mig_10, sep = " ")

traitSet <- multitype_tree %>% as_tibble() %>% filter(!is.na(label)) %>% 
  dplyr::select(label, type) %>%
  mutate(value = if_else(type == "Y", 1, 0)) %>%
  transmute(entry = paste0(label, "=", value)) %>%
  pull(entry) %>%
  paste(collapse = ",")

vars_json <- data.frame(
  index, 
  tree = write.tree(tree, digits=16), 
  treeHeight, 
  treeLength,
  lambda = paste(lambda_0, lambda_1, sep = " "), 
  samplingProportion = paste(samplingProportion_0, samplingProportion_1, sep = " "), 
  rho = paste(rho_0, rho_1, sep = " "),
  mu = paste(mu_0, mu_1, sep = " "), 
  psi = paste(psi_0, psi_1, sep= " "), 
  migrationRate = migrationRate, 
  kappa, 
  siteShape, 
  clockRate,
  clockSD, 
  taxonRange, 
  nBranches, 
  spikeShape = paste(spikeShape_0, spikeShape_1, sep= " "), 
  spikeMean = paste(spikeMean_0, spikeMean_1, sep= " "),
  origin, 
  divRate, 
  SACount, 
  timeTraitSet, 
  nSpikes,
  traitSet = traitSet 
)

JSON_str <- toJSON(vars_json, indent = 1)
write(JSON_str, paste0("truth/vars_", index, ".json"))
