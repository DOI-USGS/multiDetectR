# marine_pareto: marine cost-and-richness analysis

This `targets` workflow relates species richness to sampling effort and cost for the Government Point design experiment, and finds the cost-efficient designs with a Pareto front.
It is the second marine analysis in the manuscript (Results, "Marine eDNA example"; Supplement S6) and the source of Figure `pareto_front.jpg`.
The folder was named `marine/` until December 2026.

## Inputs

- `Lafferty_Pareto_Front_data.csv`, a precomputed design table supplied by K. Lafferty, read from `MULTIDETECTR_DATA/input/marine/` (default: the `data-release` checkout next to the package).
  It is not derived from the data-package read tables, so changes to the taxonomic calls do not change it.

## What it does

- `make_cost_grid()`: prices all 200 designs (1 to 10 sites, 1 to 2 field samples, 1 to 10 molecular replicates) at $100 per site, $100 per field sample, $5 per replicate, and $500 per event.
- `fit_richness_powerlaw()`: fits log(richness) against log(effort) and log(cost) with `MCMCglmm`, where effort is the total number of molecular replicates (sites x samples x replicates).
- `pareto_front()`: marks the non-dominated designs and the knee, and draws the figure.

## Outputs

- `outputs/`: `edna_cost_scenarios.csv`, `pareto_front.csv`, `pareto_knee.csv`, and `richness_model_convergence.txt`.
- `figures/pareto_front.jpg`.

## Running

From this directory: `Rscript -e 'targets::tar_make()'`.
The workflow uses a fixed random seed.

## Other folders

- `retired_occstan/` and `retired_sandbox/`: the earlier occStan marine analysis, retired in October 2026 and kept for history.
  Their scripts still point at the old `marine/` folder name and are not run.
