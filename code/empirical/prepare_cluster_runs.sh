#!/usr/bin/env bash
# Build one self-contained SLURM run folder per empirical analysis (12 chains each): the XML
# to run, its data config, the cluster jar with its version.xml, run.sh, resume.sh and a
# MANIFEST.txt recording the repository commit and file checksums.
#
# Usage: code/empirical/prepare_cluster_runs.sh [date tag] [output root]
#   date tag     folder prefix, default today as ddmmyy
#   output root  default ~/Cluster
# Environment: CLUSTER_JAR_DIR, directory holding MultiTypeSpikeModel.jar and version.xml
#   (default ~/code/beast_and_friends/MultiTypeSpikeModel/artifacts/cluster).
#
# Submit on the cluster with `sbatch run.sh` inside each folder; resume chains that stopped
# early with `sbatch --array=<task ids> resume.sh`.

set -euo pipefail
source "$(dirname "$0")/analysis_spec.sh"
REPO_ROOT="$(cd "$EMPIRICAL_DIR/../.." && pwd)"

TAG=${1:-$(date +%d%m%y)}
OUT_ROOT=${2:-$HOME/Cluster}
JAR_DIR=${CLUSTER_JAR_DIR:-$HOME/code/beast_and_friends/MultiTypeSpikeModel/artifacts/cluster}
CHAIN_LENGTH=200000000
LOG_EVERY=20000
WALL_TIME=250:00:00

for f in MultiTypeSpikeModel.jar version.xml; do
  [ -f "$JAR_DIR/$f" ] || { echo "Missing $JAR_DIR/$f" >&2; exit 1; }
done
COMMIT=$(git -C "$REPO_ROOT" rev-parse --short HEAD)
DIRTY=$(git -C "$REPO_ROOT" status --porcelain -- code data | grep -q . && echo " (uncommitted changes in code/ or data/)" || true)

job_script() {  # <analysis> <xml> <config> <resume|overwrite>
  local cleanup=""
  [ "$4" = resume ] && cleanup='rm -f "out_inf_${SEED}.xml"'
  cat <<EOF
#!/bin/bash
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --time=$WALL_TIME
#SBATCH --mem-per-cpu=16G
#SBATCH --job-name=$1
#SBATCH --array=1-${#SEEDS[@]}
#SBATCH --constraint=EPYC_9654

module load stack/.2024-06-silent gcc/12.2.0 openjdk/17.0.8.1_1

seeds=(${SEEDS[*]})
SEED=\${seeds[\$((SLURM_ARRAY_TASK_ID-1))]}
echo "Starting chain \$SLURM_ARRAY_TASK_ID ($4) with seed \$SEED"
$cleanup

java -Xmx100g \\
  --module-path=/cluster/software/stacks/2024-06/spack/opt/spack/linux-ubuntu22.04-x86_64_v3/gcc-12.2.0/javafx-20.0.1-3yh2tfmjuuvehv2uhgfvswuwzcushdow/lib \\
  --add-modules javafx.controls,javafx.fxml \\
  -jar MultiTypeSpikeModel.jar \\
  -version_file version.xml \\
  -threads 8 \\
  -seed "\$SEED" \\
  -DF $3 \\
  -DFout "out_inf_\${SEED}.xml" \\
  -stateFile "inference_\${SEED}.xml.state" \\
  -$4 $2
EOF
}

for analysis in "${ANALYSIS_NAMES[@]}"; do
  analysis_spec "$analysis"
  dir="$OUT_ROOT/${TAG}_IE_multitypespike_terrain_${analysis}"
  if [ -e "$dir" ]; then echo "$dir exists; not overwriting" >&2; exit 1; fi
  mkdir -p "$dir"

  write_analysis_xml "$analysis" "$dir/$XML"
  cp "$BEAST_DIR/configs/$CFG" "$dir/"
  cp "$JAR_DIR/MultiTypeSpikeModel.jar" "$JAR_DIR/version.xml" "$dir/"
  job_script "$analysis" "$XML" "$CFG" overwrite > "$dir/run.sh"
  job_script "$analysis" "$XML" "$CFG" resume    > "$dir/resume.sh"
  chmod +x "$dir/run.sh" "$dir/resume.sh"

  # Every run must have the same chain length and sampling frequency
  run_line=$(grep -m1 '<run id="mcmc"' "$dir/$XML")
  [[ "$run_line" == *"chainLength=\"$CHAIN_LENGTH\""* ]] || { echo "$analysis: chainLength is not $CHAIN_LENGTH" >&2; exit 1; }
  bad_loggers=$(grep -v '^[[:space:]]*<!--' "$dir/$XML" | grep '<logger ' | grep -v "logEvery=\"$LOG_EVERY\"" || true)
  [ -z "$bad_loggers" ] || { echo "$analysis: loggers not at logEvery=$LOG_EVERY:" >&2; echo "$bad_loggers" >&2; exit 1; }

  {
    echo "analysis:      $analysis"
    echo "prepared:      $(date '+%Y-%m-%d %H:%M')"
    echo "repository:    multi-type-spike-paper @ $COMMIT$DIRTY"
    echo "xml source:    code/empirical/beast/$XML${DERIVE:+ (derived with sed: $DERIVE)}"
    echo "config:        code/empirical/beast/configs/$CFG"
    echo "chains:        ${#SEEDS[@]} (seeds ${SEEDS[*]}), chainLength $CHAIN_LENGTH, logEvery $LOG_EVERY"
    echo "sampleFromPrior: $(grep -o 'sampleFromPrior="[a-z]*"' <<< "$run_line")"
    echo "spike model:   $(grep -o 'id="useSpikeModel"[^>]*>[01]' "$dir/$XML" | sed 's/.*>//') (1 = spikes on)"
    echo
    echo "sha256:"
    (cd "$dir" && shasum -a 256 "$XML" "$CFG" MultiTypeSpikeModel.jar version.xml | sed 's/^/  /')
  } > "$dir/MANIFEST.txt"
  echo "Prepared $dir"
done
