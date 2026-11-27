# Data archive

Git tracks the code, the input data, lightweight summaries and the figures. Execution artefacts
that are large, or that can be regenerated only by rerunning MCMC, are deposited separately
(Zenodo, one versioned record linked from the paper's Data Availability statement). Unpacking the
archive into `results/` restores the layout the scripts expect.

## Tracked in Git

| Path | Content |
|---|---|
| `data/ie-languages.csv` | IE-CoR language metadata and coordinates (Heggarty et al. 2023) |
| `data/ie_languages_terrain.csv` | VRM summaries and terrain classes per language (step 01) |
| `data/IE_MTS_calibrations_mcc.tree` | starting tree for the empirical analyses |
| `code/empirical/beast/` | BEAST 2 XML and per-analysis data JSON |
| `code/simulations/beast/` | BEAST 2 XML for the simulation studies |
| `results/empirical/*.csv` | posterior, contrast and convergence summaries |
| `results/empirical/<analysis>/*.csv` | chain status and per-parameter convergence diagnostics |
| `results/simulations/calibration/calibration_summary.csv` | coverage, RMSE and bias per parameter |
| `results/simulations/spike_direct/moments_summary.csv` | spike moments, simulation versus MCMC |
| `figures/`, `manuscript/tables/` | generated figures and table bodies |

## Deposited on Zenodo

| Archive path (under `results/`) | Content | Size |
|---|---|---|
| `empirical/<analysis>/*_<seed>.log` | per-chain BEAST 2 trace logs, nine analyses | ~0.5 GB |
| `empirical/<analysis>/*_<seed>.trees` | per-chain posterior tree samples | – |
| `empirical/<analysis>/combined.log` | pooled post-burn-in samples (step 05) | ~0.5 GB |
| `simulations/spike_prior/{single-type,multi-type}/*.log` | spike prior validation samples | 18 MB |
| `simulations/spike_direct/{truth,samples}/` | exact simulated trees and spikes, BEAST spike samples | 2 MB |
| `simulations/calibration/<type>/truth/` | simulated parameters, trees, spikes and alignments, 120 replicates per model | 110 MB |
| `simulations/calibration/<type>/inference/` | inference trace logs, 120 replicates per model | 7.3 GB |

Compress each analysis folder separately (for example `empirical_main.tar.gz`) so that
individual analyses can be downloaded on their own. The `parsed_sims_cache.rds` files written by
`code/simulations/07_plot_calibration.R` are derived from the inference logs and need not be
archived.


## External inputs

| File | Source | Used by |
|---|---|---|
| `data/raw/vrm_1KMmd_GMTEDmd.tif` | EarthEnv topography, Vector Ruggedness Measure, 1 km, median of GMTED2010 (Amatulli et al. 2018, *Scientific Data* 5, 180040; https://www.earthenv.org/topography) | steps 01 and 07 |

The raster (818 MB) is not redistributed. Download it into `data/raw/` or point the `VRM_RASTER`
environment variable at a local copy.
