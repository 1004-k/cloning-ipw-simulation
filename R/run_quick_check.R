# ============================================================
# run_quick_check.R
# Tiny smoke test. Do not use for full simulation results.
# ============================================================

source("R/00_packages_config.R")
source("R/01_dgm.R")
source("R/02_weights_estimators.R")
source("R/03_truth.R")
source("R/05_make_tables.R")
source("R/04_run_simulation.R")

cfg <- make_config(
  seed = 20260525L,
  n = 800L,
  B = 2L,
  K = 8L,
  G = 3L,
  n_truth = 5000L,
  gamma_values = c(0.0, 0.6),
  scenario_families = c("baseline", "grace"),
  grace_regimes = c("stable", "stress"),
  model_specs = c("rich_aligned", "omit_ltv", "minimal"),
  implementations = c("recommended", "equivalence"),
  include_negative_controls = FALSE,
  out_dir = "output_quick"
)

res <- run_simulation_grid(cfg)
print(res$truth)
print(make_manuscript_table_primary(res$perf))
print(res$equivalence)
