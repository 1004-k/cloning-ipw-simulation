# Precomputed simulation outputs

These CSV files are precomputed outputs from the full simulation grid. They allow users to inspect the derived summaries without re-running the full Monte Carlo simulation.

Files:

- `truth_smmr.csv`: Monte Carlo target values for baseline, grace-stable, and grace-stress scenarios.
- `raw_smmr.csv`: replicate-level estimates, standard errors, weights, and truth values.
- `perf_smmr.csv`: scenario-level operating characteristics summarised from the replicate-level results.
- `equivalence_check_baseline.csv`: numerical equivalence check comparing direct IPW with redundant cloned IPW in baseline-distinguishable strategies.

The full simulation can be re-run from `R/run_full_smmr.R`, but it is computationally heavier than the quick smoke test.
