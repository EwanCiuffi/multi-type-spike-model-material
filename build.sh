#!/usr/bin/env bash
# Regenerate the summaries, figures and tables from the posterior logs and
# simulation outputs.
#
#   ./build.sh
#
# Expects the posterior logs and simulation outputs in results/ (see README.md) and
# LogCombiner on the PATH (or LOGCOMBINER set) to pool the usable chains;
# BEAST runs themselves are launched separately with the code/*/0*_run_*.sh scripts.

set -euo pipefail
cd "$(dirname "$0")"

LOG_DIR="$(mktemp -d)"

for step in \
    code/empirical/04_assess_convergence.R \
    code/empirical/05_combine_chains.sh \
    code/empirical/06_summarise_posteriors.R \
    code/empirical/07_plot_terrain_map.R \
    code/empirical/08_plot_empirical_results.R \
    code/simulations/05_plot_spike_prior_validation.R \
    code/simulations/06_plot_spike_direct_validation.R \
    code/simulations/07_plot_calibration.R \
    code/write_tables.R \
    code/write_numbers.R; do
  echo "--- $step"
  case "$step" in *.sh) runner=bash ;; *) runner=Rscript ;; esac
  "$runner" "$step" > "$LOG_DIR/$(basename "$step").log" 2>&1 || { echo "FAILED, see $LOG_DIR"; exit 1; }
done

for tex in code/schematics/*.tex; do
  echo "--- $tex"
  pdflatex -interaction=nonstopmode -output-directory=figures/schematics "$tex" > "$LOG_DIR/$(basename "$tex").log" 2>&1 \
    || { echo "FAILED, see $LOG_DIR"; exit 1; }
done
rm -f figures/schematics/*.aux figures/schematics/*.log

echo "Done; logs in $LOG_DIR"
