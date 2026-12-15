# Compatibility models and strategy-specific risks in clone-censor-weighting

R code for the simulation study *Compatibility-model structure and strategy-specific risk
bias in clone-censor-weighting: a simulation study* (Geonwoo Kim).

The study compares pooled, phase-specific and known-probability (oracle) compatibility
models for grace-period treatment strategies analysed by cloning, artificial censoring
and inverse probability weighting. It reports bias, coverage and weight diagnostics for
both strategy-specific risks and their difference. All steps run in R: data generation,
model fitting, reference risks, summaries, tables and figures.

## Repository structure

```
reproduce.R              runs the complete pipeline (see "Reproducing the results")
R/                       functions sourced by the scripts
  setup.R                  shared settings and helpers
  logit_solver.R           Newton-Raphson logistic regression (compiled or pure R)
  revision_analysis.R      compatibility models, weights, risk estimator, replicate driver
  fast_compatibility.R     vectorized construction of cloned compatibility data
  extensions.R             extension mechanisms (G = 2 or 6, severe support, complex)
  bootstrap.R              subject bootstrap with refitted denominator models
  reference_risks.R        intervention-risk references
  summaries.R              performance summaries
  tables.R, figures.R      formatted tables and figures
cpp/fast_logit.cpp       compiled logistic solver (Rcpp/RcppEigen)
scripts/                 numbered pipeline steps and checks
legacy/R/                frozen code of the original analysis (see "Design notes")
  00_packages_config.R     configuration and shared helpers
  01_dgm.R                 data-generating mechanisms and clone construction
  02_weights_estimators.R  weights and the original fixed-time risk estimator
data/                    frozen estimates and references of the original grid (see "Data")
results/                 replicate-level outputs and numerical summaries
output/                  formatted tables and figures (generated)
```

## Requirements

- R 4.3 or later. The analyses for the paper used R 4.3.3 with data.table 1.14.10,
  sandwich 3.1-0, Rcpp 1.0.12 and RcppEigen 0.3.4.0.0.
- R packages: data.table, sandwich, jsonlite, ggplot2, patchwork, ragg, systemfonts and
  scales. Optional: Rcpp and RcppEigen (compiled solver), svglite (SVG figures), officer
  and flextable (tables in a Word file).

```r
install.packages(c("data.table", "sandwich", "jsonlite", "ggplot2", "patchwork", "ragg",
                   "systemfonts", "scales", "Rcpp", "RcppEigen", "svglite", "officer",
                   "flextable"))
```

The logistic regressions use a Newton-Raphson solver with frequency weights and step
halving. When Rcpp, RcppEigen and a C++ compiler (Rtools on Windows) are available it is
compiled from `cpp/fast_logit.cpp` on first use; otherwise an R implementation of the same
algorithm and convergence rules is used automatically. The R version gives the same
fitted values to numerical precision but is slower. Set the environment variable
`CCW_PURE_R=1` to force it.

Simulations run in parallel with forked worker processes. On Windows, where forking is
unavailable, the scripts run sequentially. Results do not depend on the number of
workers because every replicate sets its own seed.

## Reproducing the results

All commands are run from the repository root.

```sh
# Summaries, tables and figures from the saved replicate-level results (about a minute)
Rscript reproduce.R --summaries-only

# Also run every simulation that is not yet saved (many CPU-hours)
Rscript reproduce.R --all --workers 4

# Also recompute the intervention-risk references (a few minutes)
Rscript reproduce.R --all --references --workers 4
```

Each simulated cohort is saved to its own file as soon as it is complete, so an
interrupted run can be restarted with the same command and continues where it stopped.
`--partial` summarizes an incomplete grid; tables and figures are then written to
`output/tables_draft/` and `output/figures_draft/`.

`reproduce.R` runs the following steps, which can also be run individually:

| Step | Script | Main outputs (in `results/` unless stated) |
|---|---|---|
| References | `scripts/01_reference_risks.R` | `baseline_reference.json`, `reference_risks.json`, `extension_reference.json`, `existing_performance.csv` |
| | `scripts/validate_reference.R` | `independent_reference.csv` (independent implementation of the references) |
| Resume check | `scripts/check_resume.R` | sets aside incompletely written replicate files |
| Main grid | `scripts/02_run_core.R [B workers first]` | `core/*.rds` |
| Extensions | `scripts/03_run_extensions.R [B workers]` | `extensions/*.rds` |
| Bootstrap | `scripts/04_bootstrap_refit.R [outer workers n R]` | `bootstrap/*.rds`, `bootstrap_summary_n*_B*_R*.csv` |
| | `scripts/05_repair_bootstrap.R` | reruns any bootstrap cohort that stopped with an optimizer error |
| Baseline bounds | `scripts/06_baseline_bounds.R` | `baseline_treatment_clipping.csv`, `baseline_bound_sensitivity.csv`, `baseline_censor_clipping.csv` |
| Collect | `scripts/07_collect_results.R` | `core_current_*.csv`, `extensions_current_*.csv`, `bootstrap_current.csv` |
| Summaries | `scripts/08_summarize.R [--partial]` | `revision_performance.csv`, `bounds_performance.csv`, `paired_model_comparison.csv`, `extension_performance.csv`, `bootstrap_performance.csv`, `bootstrap_paired_comparison.csv`, `publication_strategy_risks.csv`, `publication_reference_bridge.csv`, `validation_summary.json` |
| Checks | `scripts/check_summaries.R` | `summary_checks.json` |
| Tables | `scripts/09_tables.R [--draft]` | `output/tables/*.csv` and `output/tables/tables.docx` |
| Figures | `scripts/10_figures.R [--draft] [--only NAME] [--no-hires]` | `output/figures/` |

The bootstrap step is run twice by `reproduce.R`: 200 outer cohorts of 5,000 individuals
with 200 resamples each, and one cohort of 50,000 individuals per regime with 500
resamples.

### Files used by `--summaries-only`

| File | Content |
|---|---|
| `data/original_raw_smmr.csv`, `data/original_truth_smmr.csv` | frozen original grid (see "Data") |
| `results/core_current_estimates.csv`, `_clipping.csv`, `_risksets.csv` | main grid, 3,000 cohorts |
| `results/extensions_current_estimates.csv` | extensions, 800 cohorts |
| `results/bootstrap_current.csv` | bootstrap check, 400 outer cohorts |
| `results/bootstrap_summary_n50000_B1_R500.csv` | representative full-size bootstrap cohorts |
| `results/baseline_bound_sensitivity.csv` | baseline bounding sensitivity |
| `results/baseline_reference.json`, `reference_risks.json`, `extension_reference.json` | intervention-risk references |
| `results/independent_reference.csv` | independent reference check |

The per-cohort checkpoint folders `results/core/`, `results/extensions/` and
`results/bootstrap/` are only needed to rerun or resume simulations; step 7 combines them
into the CSV files above.

## Data

Some simulation outputs are provided as ZIP archives to reduce file sizes. Before running the reproduction scripts, extract the archives into their corresponding directories, preserving the original file names and directory structure.

`data/original_raw_smmr.csv` holds the replicate-level estimates of the original grid
(24,000 rows): 500 cohorts of 50,000 individuals for each switching coefficient (0, 0.4,
0.8) and model specification (`rich_aligned`, `omit_ltv`, `baseline_only`, `minimal`), for
the baseline-distinguishable family (direct and redundant-clone implementations) and for
both grace-period regimes. The code uses the columns `family`, `grace_regime`,
`gamma_switch`, `implementation`, `model_spec`, `replicate`, `G`, the estimates `risk_0`,
`risk_1`, `rd` and `log_rr`, the standard errors `se_rd` and `se_log_rr`, the weight
diagnostics `ess`, `p99_weight`, `max_weight`, `n_rows` and `n_ids`, and the original
references `truth_*`.

`data/original_truth_smmr.csv` holds the original reference risks (1,000,000 trajectories
with independent event draws), one row per family and regime.

`scripts/08_summarize.R` replaces the grace-period pooled rich rows with the rerun
estimates after checking that they agree within 1e-6. All performance measures are
evaluated against the reference files in `results/`.

## Outputs and the paper

| Paper | Generated file | Source |
|---|---|---|
| Table 2 | `output/tables/Table_2.csv` | `results/revision_performance.csv` |
| Table 3 | `output/tables/Table_3.csv` | `results/revision_performance.csv` |
| Table S3 | `output/tables/Table_S3.csv` | `data/original_raw_smmr.csv` |
| Tables S4A, S4B | `output/tables/Table_S4A.csv`, `Table_S4B.csv` | `results/revision_performance.csv` |
| Table S4C | `output/tables/Table_S4C.csv` | `results/publication_strategy_risks.csv` |
| Table S5A | `output/tables/Table_S5A.csv` | `results/revision_performance.csv` |
| Table S5B | `output/tables/Table_S5B.csv` | `results/core_current_risksets.csv` |
| Table S6A | `output/tables/Table_S6A.csv` | reference files and `data/original_truth_smmr.csv` |
| Table S6B | `output/tables/Table_S6B.csv` | `results/publication_reference_bridge.csv` |
| Table S7A | `output/tables/Table_S7A.csv` | `results/core_current_clipping.csv`, `core_current_estimates.csv` |
| Table S7B | `output/tables/Table_S7B.csv` | `results/baseline_bound_sensitivity.csv` |
| Table S8A | `output/tables/Table_S8A.csv`, `Table_S8A_paired.csv` | `results/bootstrap_performance.csv`, `bootstrap_paired_comparison.csv` |
| Table S8B | `output/tables/Table_S8B.csv` | `results/bootstrap_summary_n50000_B1_R500.csv` |
| Table S9 | `output/tables/Table_S9.csv` | `results/extension_performance.csv` |
| Figures 1-3, S1, S2 | `output/figures/Figure_*.pdf` (also `.svg`, `.png`, `.tif`, `_preview.png`) | `results/revision_performance.csv`, `core_current_risksets.csv` |

Tables 1, S1 and S2 are descriptive and are not generated from results. Figures are
written as vector PDF with embedded fonts, 1200-dpi PNG and LZW-compressed TIFF, and a
180-dpi preview. Arial is used when installed, otherwise Liberation Sans.

## Design notes

**Frozen original code.** The data-generating mechanisms and estimators of the original
analysis are kept unchanged in `legacy/R/` (from commit
`41557227a46b752555fc23d7475e819fb01ec474`) and are sourced by `R/revision_analysis.R`.
The additional code does not modify them; it adds the phase-specific and oracle
compatibility models, a faster but equivalent estimator and the extensions. Comments in
these files refer to the layout of the original repository; the refitted bootstrap is in
`R/bootstrap.R`.

**Equivalence checks.**
- `scripts/check_fast_compatibility.R` confirms that the vectorized clone construction is
  identical to the original function for both regimes and every extension.
- `run_revision_rep(..., verify = TRUE)` compares the saturated weighted-hazard estimator
  with the original estimator (agreement within 1e-7).
- `scripts/08_summarize.R` requires the rerun pooled rich estimates to reproduce the
  original grid within 1e-6, checks that every planned cohort is present and compares the
  references with an independent implementation (within five combined Monte Carlo SEs).
- `scripts/check_summaries.R` recomputes every performance measure from the
  replicate-level estimates and every Wilson Monte Carlo interval.

**Seeds.** Each cohort has its own seed:
- main grid: 20260525 + 200000 + 10000 *r* + 1000 round(100 *γ*) + replicate, with
  *r* = 2 (stable) or 3 (stress);
- extensions: 40260923 + 100000 *s* + 1000 *G* + replicate, with *s* = 1 (standard),
  2 (severe support) or 3 (complex);
- bootstrap: 30260923 + 100000 *r* + outer cohort, with *r* = 1 (stable) or 2 (stress);
  resampling uses that seed + 10,000,000;
- baseline treatment clipping and bounds: 20260525 + 110000 + 1000 round(100 *γ*) + replicate.

**Reference risks.** The intervention risks simulate covariate and initiation histories in
full and integrate the event draws analytically, with common random numbers across
strategies and initiation policies (Supplementary Methods A). They use 5,000,000
trajectories in chunks of 100,000, R's Mersenne-Twister generator with inversion for normal
deviates, and seeds 2026092301 (grace-period scenarios) and 2026092302 (baseline). As
Monte Carlo quantities, references generated with a different random-number stream agree
within the reported Monte Carlo standard errors (Table S6A) but are not identical.
Summaries always use the reference files present in `results/`.

## License

MIT License (see `LICENSE`). If you use the code, please cite the article.
