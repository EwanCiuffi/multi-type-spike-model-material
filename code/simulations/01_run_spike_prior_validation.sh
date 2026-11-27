#!/usr/bin/env bash
# Spike prior validation: spikes drawn by direct simulation (sampleSpikes_*) versus
# MCMC sampling from the spike prior (inferSpikes_*), single- and multi-type.
# Output: results/simulations/spike_prior/{single-type,multi-type}/*.log

set -euo pipefail
source "$(dirname "$0")/../beast_env.sh"
XML_DIR="$REPO_ROOT/code/simulations/beast/spike_prior"

run() {  # <type> <xml stem suffix>
  mkdir -p "$REPO_ROOT/results/simulations/spike_prior/$1"
  cd "$REPO_ROOT/results/simulations/spike_prior/$1"
  beast2 -seed 1234 -overwrite "$XML_DIR/sampleSpikes_$2.xml"
  beast2 -seed 1234 -overwrite "$XML_DIR/inferSpikes_$2.xml"
}

run single-type SA
run multi-type multitype
