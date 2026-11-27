#!/usr/bin/env bash
# Pool the usable chains of each analysis (per chain_status.csv from step 04)
# into results/empirical/<analysis>/combined.log with BEAST 2 LogCombiner,
# discarding 10% burn-in per chain. Samples beyond MAX_STATE (as in step 04, so that the
# pooled samples are those whose convergence was assessed) are dropped first.
#
# Usage: code/empirical/05_combine_chains.sh [analysis ...]   (default: all)

set -euo pipefail
cd "$(dirname "$0")/../.."

LOGCOMBINER="${LOGCOMBINER:-logcombiner}"
BURNIN_PERCENT=10
MAX_STATE=300000000   # must equal MAX_STATE in 04_assess_convergence.R
TMP_DIR="$(mktemp -d)"
trap 'rm -rf "$TMP_DIR"' EXIT

if [ $# -gt 0 ]; then DIRS=("${@/#/results/empirical/}"); else DIRS=(results/empirical/*/); fi

for dir in "${DIRS[@]}"; do
  dir="${dir%/}"
  status="$dir/chain_status.csv"
  [ -f "$status" ] || { echo "Skipping $dir: run 04_assess_convergence.R first"; continue; }

  args=()
  while IFS=, read -r file _ usable; do
    if [ "$usable" = TRUE ]; then
      awk -v max="$MAX_STATE" '/^#/ || !seen++ || $1 <= max' "$dir/$file" > "$TMP_DIR/$file"
      args+=(-log "$TMP_DIR/$file")
    fi
  done < <(tail -n +2 "$status")

  if [ "${#args[@]}" -lt 4 ]; then echo "Skipping $dir: fewer than 2 usable chains"; continue; fi
  echo "Combining $(( ${#args[@]} / 2 )) chains in $dir"
  "$LOGCOMBINER" "${args[@]}" -b "$BURNIN_PERCENT" -o "$dir/combined.log" > /dev/null 2>&1
done
