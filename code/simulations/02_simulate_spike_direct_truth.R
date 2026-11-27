# Exact forward simulation of two-type birth-death-migration trees with the
# spikes implied by every observed and hidden branching event, for comparison
# with the spikes sampled by BEAST (step 03). Each process starts in type 0 at
# time 0 and runs to MAX_TIME; the BEAST comparison uses the same origin and start type.
# Output: results/simulations/spike_direct/truth/vars_<i>.json

suppressMessages({
  library(ape)
  library(rjson)
  library(dplyr)
})

OUT_DIR <- "results/simulations/spike_direct/truth"
N_TREES  <- 1000
MAX_TIME <- 5

# ---- Multi-type tree simulator with exact event timing ---------------------

.new_node <- function(type, height) {
  e <- new.env(parent = emptyenv())
  e$height     <- height
  e$type       <- type
  e$children   <- list()
  e$status     <- NA_character_
  e$mig_time   <- numeric(0)
  e$mig_from   <- integer(0)
  e$mig_to     <- integer(0)
  e$stub_times <- numeric(0) # times of hidden speciations
  e
}

simulate_multitype_tree <- function(birth_rates, death_rates, sampling_rates, migration_rates,
                                    max_time, start_type = 1L, rho = 1, min_tips = 2, max_attempts = 10000) {
  Nstates <- length(birth_rates)
  migration_rates <- as.matrix(migration_rates)
  diag(migration_rates) <- 0
  
  for (attempt in seq_len(max_attempts)) {
    time <- 0; root <- .new_node(start_type, 0); active <- list(root)
    
    repeat {
      if (length(active) == 0) break 
      types <- vapply(active, function(n) n$type, integer(1))
      lin_rates <- birth_rates[types] + death_rates[types] + sampling_rates[types] + rowSums(migration_rates[types, , drop = FALSE])
      
      dt <- rexp(1, sum(lin_rates))
      if (time + dt > max_time) {
        for (n in active) { n$height <- max_time; n$status <- "extant_pending" }
        break
      }
      
      time <- time + dt
      idx  <- sample.int(length(active), 1, prob = lin_rates)
      node <- active[[idx]]; k <- node$type
      
      ev_rates <- c(birth_rates[k], death_rates[k], sampling_rates[k], migration_rates[k, ])
      ev <- sample.int(length(ev_rates), 1, prob = ev_rates)
      
      if (ev == 1L) {          # Birth
        node$height <- time; node$status <- "birth"
        c1 <- .new_node(k, time); c2 <- .new_node(k, time)
        node$children <- list(c1, c2)
        active <- c(active[-idx], list(c1, c2))
      } else if (ev == 2L) {   # Death (Unsampled)
        node$height <- time; node$status <- "death"
        active <- active[-idx]
      } else if (ev == 3L) {   # Sampled
        node$height <- time; node$status <- "sampled"
        active <- active[-idx]
      } else {                 # Migration
        l <- ev - 3L
        node$mig_time <- c(node$mig_time, time)
        node$mig_from <- c(node$mig_from, k)
        node$mig_to   <- c(node$mig_to, l)
        node$type     <- l
      }
    }
    if (length(active) == 0) next
    
    n_extant_sampled <- 0L
    for (n in active) {
      keep <- (rho >= 1) || (runif(1) < rho)
      n$status <- if (keep) "extant_sampled" else "extant_unsampled"
      if (keep) n_extant_sampled <- n_extant_sampled + 1L
    }
    
    n_sampled <- .count_status(root, "sampled")
    if ((n_extant_sampled + n_sampled) >= min_tips) return(list(root = root))
  }
  stop("Failed to generate tree within attempt limit.")
}

.count_status <- function(node, status) {
  if (length(node$children) == 0) return(as.integer(identical(node$status, status)))
  sum(vapply(node$children, .count_status, integer(1), status = status))
}

.mark_observed <- function(node) {
  if (length(node$children) == 0) {
    node$observed <- node$status %in% c("sampled", "extant_sampled")
    return(node$observed)
  }
  obs <- FALSE
  for (ch in node$children) if (.mark_observed(ch)) obs <- TRUE
  node$observed <- obs; obs
}

.find_empirical_root <- function(node) {
  while (length(node$children) == 2) {
    left <- node$children[[1]]; right <- node$children[[2]]
    if (!left$observed) node <- right
    else if (!right$observed) node <- left
    else break
  }
  node
}

.prune_edge <- function(node, start_height, stub_times, mig_time, mig_from, mig_to) {
  mig_time <- c(mig_time, node$mig_time)
  mig_from <- c(mig_from, node$mig_from)
  mig_to   <- c(mig_to,   node$mig_to)
  
  if (length(node$children) == 0) {
    return(list(kind = "tip", node = node, length = node$height - start_height, 
                stub_times = stub_times, mig_time = mig_time, mig_from = mig_from, mig_to = mig_to))
  }
  
  left <- node$children[[1]]; right <- node$children[[2]]
  if (left$observed && right$observed) {
    return(list(kind = "internal", node = node, left = left, right = right, length = node$height - start_height, 
                stub_times = stub_times, mig_time = mig_time, mig_from = mig_from, mig_to = mig_to))
  }
  
  survivor <- if (left$observed) left else right
  new_stub_times <- c(stub_times, node$height) # time of the hidden speciation
  .prune_edge(survivor, start_height, new_stub_times, mig_time, mig_from, mig_to)
}

.collapse <- function(node, start_height) {
  res <- .prune_edge(node, start_height, numeric(0), numeric(0), integer(0), integer(0))
  mig_df <- data.frame(time = res$mig_time - start_height, from = res$mig_from, to = res$mig_to)
  mig_df <- mig_df[order(mig_df$time), , drop = FALSE]; rownames(mig_df) <- NULL
  rel_stub_times <- sort(res$stub_times - start_height) 
  
  base_list <- list(length = res$length, stub_times = rel_stub_times, mig = mig_df, end_type = res$node$type)
  
  if (res$kind == "tip") {
    c(list(is_tip = TRUE), base_list)
  } else {
    c(list(is_tip = FALSE, children = list(.collapse(res$left, res$node$height), .collapse(res$right, res$node$height))), base_list)
  }
}

reconstruct_pruned_tree <- function(sim) {
  root <- sim$root; .mark_observed(root)
  eroot <- .find_empirical_root(root)
  left_c <- .collapse(eroot$children[[1]], eroot$height)
  right_c <- .collapse(eroot$children[[2]], eroot$height)
  
  count_tips <- function(x) if (isTRUE(x$is_tip)) 1L else sum(vapply(x$children, count_tips, integer(1)))
  Ntip <- count_tips(left_c) + count_tips(right_c); Nnode <- Ntip - 1L; Ntotal <- Ntip + Nnode
  
  stub_times_list <- vector("list", Ntotal); node_type <- rep(NA_integer_, Ntotal)
  migrations <- vector("list", Ntotal); tip_label <- character(Ntip)
  
  next_tip <- 1L; next_internal <- Ntip + 1L
  edge_from <- integer(0); edge_to <- integer(0); edge_len <- numeric(0)
  
  assign_node <- function(x, parent_id) {
    id <- if (isTRUE(x$is_tip)) { tip_label[next_tip] <<- paste0("t", next_tip); t <- next_tip; next_tip <<- next_tip + 1L; t } 
    else { t <- next_internal; next_internal <<- next_internal + 1L; t }
    
    stub_times_list[[id]] <<- x$stub_times
    node_type[id]         <<- x$end_type
    migrations[[id]]      <<- x$mig
    
    edge_from <<- c(edge_from, parent_id); edge_to <<- c(edge_to, id); edge_len <<- c(edge_len, x$length)
    if (!isTRUE(x$is_tip)) { assign_node(x$children[[1]], id); assign_node(x$children[[2]], id) }
    id
  }
  
  root_id <- next_internal; next_internal <- next_internal + 1L
  node_type[root_id] <- eroot$type
  assign_node(left_c, root_id); assign_node(right_c, root_id)
  
  phy <- list(edge = cbind(edge_from, edge_to), edge.length = edge_len, Nnode = Nnode, tip.label = tip_label)
  class(phy) <- "phylo"
  
  phy$stub_times <- stub_times_list
  phy$node_type  <- node_type
  phy$migrations <- migrations
  phy$root_time  <- eroot$height  # absolute time of the first observed split
  phy
}

# ---- Spike simulator -------------------------------------------------------

# Spikes from the exact event counts and types of the simulated history.
draw_true_spikes <- function(phy, spike_shape) {
  K <- length(spike_shape)
  N_edges <- nrow(phy$edge)
  spikes <- matrix(0, nrow = N_edges, ncol = K)
  
  for (i in 1:N_edges) {
    u <- phy$edge[i, 1] # Parent node
    v <- phy$edge[i, 2] # Child node
    
    mig_df <- phy$migrations[[v]]
    stubs  <- phy$stub_times[[v]]
    
    # Type of the observed branching event: the lineage state at the start of the branch
    start_type <- if (!is.null(mig_df) && nrow(mig_df) > 0) mig_df$from[1] else phy$node_type[v]
    obs_event_type <- start_type
    
    # Type of each hidden branching event
    stub_types <- integer(length(stubs))
    if (length(stubs) > 0) {
      for (s in 1:length(stubs)) {
        t_stub <- stubs[s]
        if (is.null(mig_df) || nrow(mig_df) == 0) {
          stub_types[s] <- start_type
        } else {
          # last migration before this hidden event
          migs_before <- mig_df[mig_df$time <= t_stub, ]
          if (nrow(migs_before) == 0) {
            stub_types[s] <- start_type
          } else {
            stub_types[s] <- migs_before$to[nrow(migs_before)]
          }
        }
      }
    }
    
    # Tabulate hidden events per type
    hidden_counts <- table(factor(stub_types, levels = 1:K))
    
    # Draw true spikes
    for (k in 1:K) {
      n_hidden <- as.integer(hidden_counts[k])
      
      # The observed speciation is attributed to the type it occurred in
      obs_event <- if (k == obs_event_type) 1 else 0
      
      n_spikes <- n_hidden + obs_event
      
      if (n_spikes > 0) {
        spikes[i, k] <- rgamma(1, shape = n_spikes * spike_shape[k], scale = 1 / spike_shape[k])
      } else {
        spikes[i, k] <- 0.0
      }
    }
  }
  
  phy$spikes <- spikes
  return(phy)
}

# ---- Generate 100 annotated trees ------------------------------------------

set.seed(42)

# Two-type model
spike_shape_params <- c(1.0, 1.0)

generated_trees <- list()

cat("Simulating", N_TREES, "trees with true multi-type spikes...\n")
for (i in seq_len(N_TREES)) {
  
  # Simulate the multi-type tree
  sim <- simulate_multitype_tree(
    birth_rates     = c(1.5, 0.8),
    death_rates     = c(0.4, 0.2),
    sampling_rates  = c(0.5, 0.5),
    migration_rates = matrix(c(0, 0.15, 0.1, 0), nrow = 2, byrow = TRUE),
    max_time        = MAX_TIME,
    min_tips        = 20
  )
  
  # Prune to the sampled tree, keeping exact event times
  phy <- reconstruct_pruned_tree(sim)
  
  # Types of the observed events and the true spikes
  phy <- draw_true_spikes(phy, spike_shape = spike_shape_params)
  
  generated_trees[[i]] <- phy
}
cat("Done! All", N_TREES, "trees successfully generated and annotated.\n")

# ---- Export to JSON for BEAST 2 ------------------------------------------

dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

cat("Exporting simulated trees and parameters to flat JSON files...\n")

# Simulation parameters
lam_val    <- c(1.5, 0.8)
mu_val     <- c(0.4, 0.2)
psi_val    <- c(0.5, 0.5)
rho_val    <- c(1.0, 1.0)
mig_01_val <- 0.15
mig_10_val <- 0.1
spikeShape_val <- c(1.0, 1.0)
spikeMean_val  <- c(1.0, 1.0) 

for (i in 1:length(generated_trees)) {
  
  phy <- generated_trees[[i]]
  
  tree_str <- write.tree(phy, digits = 16)
  treeLength <- sum(phy$edge.length)
  
  nodeHeights <- node.depth.edgelength(phy) 
  treeHeight  <- max(nodeHeights)
  tipAges     <- treeHeight - nodeHeights[1:Ntip(phy)]
  origin      <- phy$root_time + treeHeight
  stopifnot(origin <= MAX_TIME + 1e-8)
  
  tip_types <- phy$node_type[1:Ntip(phy)] - 1 
  traitSet <- paste0(phy$tip.label, "=", tip_types, collapse = ",")
  
  timeTraitSet <- paste0(phy$tip.label, "=", tipAges, collapse = ",")
  
  # Map spikes to BEAST2 node order
  N_total_nodes <- Ntip(phy) + Nnode(phy)
  beast_spikes <- matrix(0.0, nrow = N_total_nodes, ncol = 2) # [Node, Type]
  
  for(e in 1:nrow(phy$edge)) {
    child_node <- phy$edge[e, 2]
    beast_spikes[child_node, 1] <- phy$spikes[e, 1]
    beast_spikes[child_node, 2] <- phy$spikes[e, 2]
  }
  
  # Flatten by row to match BEAST2 parameter array
  flat_spikes <- as.vector(t(beast_spikes))
  trueSpikes_str <- paste(flat_spikes, collapse = " ")
  
  vars_json <- data.frame(
    index = i,
    tree = tree_str,
    treeHeight = treeHeight,
    treeLength = treeLength,
    lambda = paste(lam_val, collapse = " "),
    mu = paste(mu_val, collapse = " "),
    psi = paste(psi_val, collapse = " "),
    samplingProportion = paste(psi_val / (psi_val + mu_val), collapse = " "),
    taxonRange = paste(seq(1, Ntip(phy)), collapse = ","),
    nBranches = nrow(phy$edge),
    spikeShape = paste(spikeShape_val, collapse = " "),
    spikeMean = paste(spikeMean_val, collapse = " "),
    origin = origin,           # age of the process start, measured from the youngest tip
    rho = paste(rho_val, collapse = " "),
    migrationRate = paste0(mig_01_val, " ", mig_10_val),
    divRate = paste(lam_val - mu_val, collapse = " "),
    SACount = 0, # no sampled ancestors (r = 1)
    r = 1,
    traitSet = traitSet,
    timeTraitSet = timeTraitSet,
    nSpikes = length(flat_spikes),
    trueSpikes = trueSpikes_str, 
    stringsAsFactors = FALSE
  )
  
  JSON_str <- rjson::toJSON(as.list(vars_json), indent = 1)
  write(JSON_str, file.path(OUT_DIR, paste0("vars_", i, ".json")))
}

message("Wrote ", length(generated_trees), " files to ", OUT_DIR)

