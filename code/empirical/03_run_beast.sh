#!/usr/bin/env bash
# Run the MCMC chains of one empirical analysis locally. Each chain writes
# <xml stem>_<seed>.log/.trees into results/empirical/<analysis>/.
#
# Usage: code/empirical/03_run_beast.sh <analysis> [seed ...]
#   Without seeds, runs the default chains sequentially. For the cluster, build the
#   run folders with prepare_cluster_runs.sh instead.

set -euo pipefail
source "$(dirname "$0")/../beast_env.sh"
source "$(dirname "$0")/analysis_spec.sh"

ANALYSIS=${1:-}
analysis_spec "$ANALYSIS"
shift || true
[ $# -gt 0 ] && SEEDS=("$@")

OUT_DIR="$REPO_ROOT/results/empirical/$ANALYSIS"
mkdir -p "$OUT_DIR"
cd "$OUT_DIR"

RUN_XML="$OUT_DIR/$XML"
write_analysis_xml "$ANALYSIS" "$RUN_XML"

for seed in "${SEEDS[@]}"; do
  beast2 -seed "$seed" -df "$BEAST_DIR/configs/$CFG" -overwrite "$RUN_XML"
done
