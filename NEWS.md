# multiDetectR (development version)

## New features

* `estimate_p_truncated()` gives a zero-truncated estimate of the per-replicate
  detection chance from the positive parent units only, with a
  profile-likelihood interval (suggested by K. Lafferty).
* `estimate_theta()`, `allocate_scenarios()`, and `allocate_uncertain()`
  estimate detection chances from counts and carry their uncertainty into the
  design.

## Shiny app

* The three single-species tabs are now one "Single species" tab, with an
  optional setup-cost column (default $0).
* The "Estimate detection chances" tab sends its estimates only to the Single
  species tab, and it has a new zero-truncated replicate calculator.
* Wording follows co-author feedback: levels are described as outer and inner,
  and the help defines detection strength and the cost per unit.

# multiDetectR 0.1.0

* First release.
