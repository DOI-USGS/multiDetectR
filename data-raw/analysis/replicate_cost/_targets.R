## Replicate pricing and pooling for the marine example (Table 1, Supplement S6).
##
## 1. Read the May 2024 12S replicate experiment from the v8 data deposit,
##    with the screened calls.
## 2. Fit a three-level occupancy model per taxon (position, filter, PCR).
## 3. Find the best designs under five replicate scenarios from the medians.
## 4. Check the pool dilution mechanism against the pools in the same run.
## 5. Check that the design code reproduces Kevin Lafferty's table from his
##    earlier inputs (reference/).
##
## Run from this directory: Rscript -e 'targets::tar_make()'
library(targets)
tar_source("R")
tar_option_set(packages = c("occStan", "rstan"))

list(
  tar_target(deposit_dir, locate_deposit(), cue = tar_cue(mode = "always")),
  tar_target(manifest_file, file.path(deposit_dir, "MANIFEST.csv"),
             format = "file"),
  tar_target(inputs, may2024_inputs(deposit_dir, manifest_file)),
  tar_target(detections, detection_table(inputs)),

  tar_target(occ_fit, fit_occupancy_3(detections)),
  tar_target(occ_medians, occupancy_medians(occ_fit)),
  tar_target(occ_convergence, occupancy_convergence(occ_fit)),
  tar_target(designs, replicate_designs(occ_medians)),

  tar_target(reference_file, "reference/model_estimates_3_data_3_model.csv",
             format = "file"),
  tar_target(reference_designs,
             replicate_designs(read_reference_estimates(reference_file))),
  tar_target(port_check, check_port(reference_designs)),

  tar_target(pool_rows, pool_dilution(inputs)),
  tar_target(pool_summary, pool_dilution_summary(pool_rows)),

  tar_target(outputs, write_outputs(list(
    occupancy_fit = occ_fit,
    occupancy_medians = occ_medians,
    occupancy_convergence = occ_convergence,
    replicate_designs = designs,
    replicate_designs_reference = reference_designs,
    port_check = port_check,
    pool_dilution_rows = pool_rows,
    pool_dilution_bins = pool_summary$bins,
    pool_dilution_summary = pool_summary$summary)), format = "file")
)
