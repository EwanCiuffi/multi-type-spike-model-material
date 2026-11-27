#!/usr/bin/env bash
#SBATCH --time=200:00:00
#SBATCH --mem-per-cpu=8G
#SBATCH --cpus-per-task=1
#SBATCH --array=1-120
#SBATCH --constraint=EPYC_9654
#
# One replicate of the calibration study: draw parameters from the prior, simulate
# a tree (ReMASTER), spikes and a 2,500-site alignment, then run inference. Retries
# until the inference log exists (rejected trees are resimulated).
#
# Usage: sbatch code/simulations/04_run_calibration_replicate.sh <single-type|multi-type>
#        (or pass the replicate index as a second argument outside SLURM)
# Output: results/simulations/calibration/<type>/{truth,inference}/

set -euo pipefail
# Under SLURM the script runs from a spool copy, so the repository is the submission directory
source "${SLURM_SUBMIT_DIR:-$(dirname "$0")/../..}/code/beast_env.sh"

TYPE=${1:?model type: single-type or multi-type}
INDEX=${SLURM_ARRAY_TASK_ID:-${2:?replicate index}}
case "$TYPE" in
  single-type) STEM=skyline ;;
  multi-type)  STEM=multitype ;;
  *) echo "Unknown type '$TYPE'" >&2; exit 1 ;;
esac

XML_DIR="$REPO_ROOT/code/simulations/beast/calibration"
HELPERS="$REPO_ROOT/code/simulations/helpers"
cd "$REPO_ROOT/results/simulations/calibration/$TYPE"
mkdir -p truth inference

until [ -f "inference/inference_${INDEX}.log" ]; do
  rm -f "truth/vars_${INDEX}.json"
  beast2 -D index="$INDEX" -overwrite "$XML_DIR/simulateTruth_${STEM}.xml" || continue
  Rscript "$HELPERS/params_to_json_${TYPE/-/_}.R" "$INDEX"
  [ -f "truth/vars_${INDEX}.json" ] || continue  # tree rejected
  beast2 -df "truth/vars_${INDEX}.json" -overwrite "$XML_DIR/simulateSpikes_${STEM}.xml"
  Rscript "$HELPERS/spikes_to_json.R" "$INDEX"
  beast2 -df "truth/vars_${INDEX}.json" -overwrite "$XML_DIR/simulateAlignment.xml"
  Rscript "$HELPERS/alignment_to_json.R" "$INDEX"
  beast2 -df "truth/vars_${INDEX}.json" -seed "$INDEX" \
    -stateFile "inference/inference_${INDEX}.xml.state" -overwrite "$XML_DIR/inferParameters_${STEM}.xml" \
    || sleep 5
done
