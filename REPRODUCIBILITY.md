# Reproducibility notes

## Recommended workflow

From the repository root:

```r
source("R/run_quick_check.R")
```

For a small development run:

```r
source("R/run_pilot.R")
source("R/run_after_pilot_make_outputs.R")
```

To recreate the manuscript-ready tables and figures from the included precomputed results:

```r
source("R/run_make_outputs.R")
```

The wrapper uses:

- `R/07_make_manuscript_outputs.R` for all tables and all figures except Figure 1
- `R/08_make_figure1.R` for Figure 1

## Precomputed results

The full simulation outputs are supplied in `data/precomputed/` because the full grid is heavier than the smoke test and pilot run.

## Generated folders

The scripts may create:

```text
output_quick/
output_pilot/
output_full_parallel_12/
manuscript_final_outputs_v7/
manuscript_final_outputs_v9/
```

These folders are ignored by `.gitignore` because they are generated outputs.
