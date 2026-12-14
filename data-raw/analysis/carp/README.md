# carp: freshwater (Burns Harbor) example

This `targets` workflow is the freshwater example in the manuscript (Results, "Freshwater eDNA example"; Supplement S7).
It uses U.S. Fish and Wildlife Service eDNA metabarcoding data from Burns Harbor, Lake Michigan, 2023 to 2025.

## Inputs

- `all_species.csv`, read from `MULTIDETECTR_DATA/input/carp/` (default: the `data-release` checkout next to the package).
  The raw data are not in this repository; see `data/README.md`.
- Each `SiteID_ID` is one sampling record: an agency prefix and a sampling timestamp.
  The 302 records fall in five sampling events (July 2023; May, July, and October 2024; July 2025), and each record belongs to one event.
  Most records have one sequencing library; 20 have three and two have two.

## What it does

- Two- and three-level `occStan` occupancy fits per species, with plots and allocation summaries.
- Species accumulation and turnover across sampling locations, and richness across one, two, and three molecular replicates at the locations with triplicates.

## Outputs

Summaries go to `MULTIDETECTR_DATA/output/carp/`, and figures to `figures/`.

## Running

`_targets.yaml` at the package root points to this workflow, so run `Rscript -e 'targets::tar_make()'` from the package root.
