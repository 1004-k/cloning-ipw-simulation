# Design role of cloning in target trial emulation

This repository contains R code, precomputed simulation outputs, and manuscript-ready tables and figures for a methodological simulation study on cloning, artificial censoring, and inverse-probability weighting in target trial emulation.

The study separates two settings:

1. **Strategies distinguishable at time zero**: each eligible individual is compatible with one strategy at baseline, so a direct inverse-probability-weighted implementation can represent the specified contrast.
2. **Strategies not distinguishable at time zero**: an eligible individual may initially be compatible with multiple strategies, as in grace-period strategies. Cloned records represent this multiple initial compatibility and are artificially censored when the observed history becomes incompatible with an assigned strategy.

Cloning is treated as a design-representation device, not as a universally superior estimator. It does not by itself solve confounding, positivity problems, or nuisance-model misspecification.

## Repository structure

```text
R/                         R functions and driver scripts
data/precomputed/          Precomputed simulation outputs
outputs/tables/            Manuscript table CSVs
figures/manuscript/        Manuscript figure PNG files
docs/                      Simulation design and methodological notes
```

## Manuscript-ready outputs

The manuscript-ready outputs are generated as follows:

- **All tables and all figures except Figure 1** are created by `R/07_make_manuscript_outputs.R`.
- **Figure 1 only** is created by `R/08_make_figure1.R`.

To recreate the manuscript-output bundle from the included precomputed simulation results, run:

```r
source("R/run_make_outputs.R")
```

This creates `manuscript_final_outputs_v9/`. The wrapper first runs `R/07_make_manuscript_outputs.R`, then replaces Figure 1 using `R/08_make_figure1.R`.

## Quick check

A small software smoke test can be run with:

```r
source("R/run_quick_check.R")
```

This creates `output_quick/`. It is intended only to check that the code runs.

## Pilot run

```r
source("R/run_pilot.R")
source("R/run_after_pilot_make_outputs.R")
```

## Full simulation template

```r
source("R/run_full_smmr.R")
```

The full run is computationally heavier than the smoke test and pilot run. Precomputed outputs are included in `data/precomputed/` so that tables and figures can be inspected without re-running the full simulation grid.

## Required R packages

The scripts use:

- `data.table`
- `survival`
- optionally `sandwich`

`R/00_packages_config.R` checks required packages and attempts to install missing packages when needed.

## Main precomputed files

```text
data/precomputed/truth_smmr.csv
data/precomputed/raw_smmr.csv
data/precomputed/perf_smmr.csv
data/precomputed/equivalence_check_baseline.csv
```

## Output interpretation

- `rich_aligned` is a rich measured-history nuisance model, not an oracle model.
- `cloned_redundant_ipw` is an equivalence check, not a recommended primary implementation.
- `cloned_censoring_ipw` represents grace-period or initially non-distinguishable strategies.
- `grace_regime = stable` is the primary grace-period scenario.
- `grace_regime = stress` is a secondary positivity-stress scenario.
- Effective sample size is computed over weighted analysis rows.
