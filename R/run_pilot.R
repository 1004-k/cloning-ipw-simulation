# ============================================================
# run_pilot.R
# Moderate pilot run. Use to inspect qualitative patterns before full run.
# ============================================================

source("R/00_packages_config.R")
source("R/01_dgm.R")
source("R/02_weights_estimators.R")
source("R/03_truth.R")
source("R/05_make_tables.R")
source("R/04_run_simulation.R")

cfg <- make_config(
  seed = 20260525L,
  n = 5000L,
  B = 20L,
  K = 20L,
  G = 4L,
  n_truth = 50000L,
  beta_treatment = log(0.80),
  gamma_values = c(0.0, 0.4, 0.8),
  scenario_families = c("baseline", "grace"),
  grace_regimes = c("stable", "stress"),
  model_specs = c("rich_aligned", "omit_ltv", "baseline_only", "minimal"),
  implementations = c("recommended", "equivalence"),
  include_negative_controls = FALSE,
  out_dir = "output_pilot"
)

res <- run_simulation_grid(cfg)
print(res$perf)
print(res$equivalence)
