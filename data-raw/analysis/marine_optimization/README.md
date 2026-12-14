# marine_optimization: marine sampling-optimization example (release v8)

This `targets` workflow is the marine optimization example in the manuscript.
It ports Kevin Lafferty's Point Conception analysis (mixture-model fits, the one-pass allocation rule, the rule-versus-grid check, the visit bands, and the location curves) and runs it on analysis release v8 of the Point Conception data package (Altstatt et al. 2026, doi:10.5061/dryad.1rn8pk1bx).
The folder was named `marine_v8/` until December 2026.
`README_port_r12c.md` records how the port was built on the earlier release r12c, which is kept for comparison in `../marine_r12c/`.

## Inputs

- The v8 deposit, a folder named `dryad_2026-11-18_v8/`.
  `_targets.R` looks for it in `CI_DEPOSIT`, then in `MULTIDETECTR_DATA/input/marine/`, then in the parent folders of this directory (the repository root holds it).
  Every file read is checked against the deposit's `MANIFEST.csv`.
- `costs.csv`: per-level costs in technician hours at US$30 per hour.

## Outputs

- `out_v8/`: fits (`fits.rds`, `fits_template.rds`), summary tables (`t_*.csv`), and the design tables under `out_v8/costs_hours_2026-10-11_template/`.
  The manuscript's design numbers come from `rule_visits_fixed_12S_COI_template_<date>_v8_V6low.csv` in that folder.
- `out_v8/t_a_sensitivity_rule.csv`: the extract-fraction check (designs at a = 0.01 against a = 0.03), from the targets `template_a001`, `t_designs_a001`, `t_rule_a001`, and `t_a_sens` (script `R/33_a_sensitivity.R`).
- `handoff_out/`: Kevin's handoff tables, written by scripts 12, 30, 31, and 32.

## Running

From this directory:

```sh
nohup Rscript -e 'targets::tar_make()' > tar_make.log 2>&1 &
```

- A full run takes 7 to 17 hours; the two template fits take about 2.6 hours each.
- Do not export `COSTTAG`, `SCREEN`, `A`, `FITS`, or `RULE_A` before running; `_targets.R` unsets them, because the steps run in `callr` processes that inherit the environment.
- `R12C_WORKERS` greater than 1 needs the `crew` package.
- `handoff_out/` must exist before scripts 30 and 31 run.
- `verify_against_handoff.R` compares outputs with Kevin's r12c handoff tables, so on v8 it reports differences by design.
