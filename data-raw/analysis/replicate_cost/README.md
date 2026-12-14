# replicate_cost: replicate pricing, pooling, and grid validation

This `targets` workflow produces Table 1, the pooling results, and the continuous-grid validation in the manuscript (Results; Supplement S6).
It uses the May 2024 12S replicate experiment in analysis release v8 of the Point Conception data package (`dryad_2026-11-18_v8/`, located as in `../marine_optimization/`).

## What it does

- Reads the experiment with the screened calls (`R/deposit.R`): 15 sampling positions, two filters each, and up to ten independently sequenced PCRs per filter.
- Fits an intercept-only three-level `occStan` occupancy model to each of the 78 taxa (`R/occupancy.R`); this is the slow step.
- Finds the best designs under five ways of pricing and pooling replicates at $1,500, $3,000, and $6,000 (`R/designs.R`), and checks that the code reproduces K. Lafferty's earlier table from `reference/model_estimates_3_data_3_model.csv` (target `port_check`).
- Tests pool dilution and projects pooled efficiency for 2 to 10 PCRs per pool (`R/pool_dilution.R`, a port of K. Lafferty's `pool_dilution_test.py`).
- Compares the closed-form price of a detection with a 1,600 by 1,200 grid of continuous designs for every taxon (`R/grid_check.R`).

## Outputs

`outputs/`: `occupancy_*.csv`, `replicate_designs*.csv`, `port_check.csv`, `pool_dilution_*.csv`, `pool_projection.csv`, and `grid_check_*.csv`.

## Running

From this directory: `Rscript -e 'targets::tar_make()'`.
The occupancy fits take the most time; once they exist, the other targets run in seconds.
Changing `tar_option_set(packages = ...)` invalidates every target, including the fits.
