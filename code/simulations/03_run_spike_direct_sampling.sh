#!/usr/bin/env bash
# Spikes sampled by BEAST on each tree simulated in step 02, four runs at a time.
# Output: results/simulations/spike_direct/samples/rep_<i>.log

set -euo pipefail
source "$(dirname "$0")/../beast_env.sh"

cd "$REPO_ROOT/results/simulations/spike_direct"
mkdir -p samples
run_one() {
  beast2 -df "truth/vars_$1.json" -overwrite "$REPO_ROOT/code/simulations/beast/spike_direct/sampleSpikes.xml" > /dev/null 2>&1
}
export -f run_one beast2
export REPO_ROOT BEAST_JAR JAVAFX_LIB
ls truth/vars_*.json | sed -E 's/.*vars_([0-9]+)\.json/\1/' | xargs -P 4 -I{} bash -c 'run_one {}'
