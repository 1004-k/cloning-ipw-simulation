# ============================================================
# 09_bootstrap_sensitivity.R
# Optional nonparametric bootstrap sensitivity analysis.
#
# Purpose:
#   The main simulation uses robust/clustered standard errors for speed.
#   Those standard errors treat the estimated nuisance weights as fixed.
#   This optional script re-estimates the treatment/censoring weights inside
#   bootstrap samples, providing a supplemental check for selected scenarios.
#
# Recommended use:
#   Run on a small number of representative scenarios after the full simulation,
#   not inside every Monte Carlo replicate.
# ============================================================

source("R/00_packages_config.R")
source("R/01_dgm.R")
source("R/02_weights_estimators.R")
source("R/03_truth.R")
source("R/05_make_tables.R")

bootstrap_resample_observed <- function(observed_dt, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  dt <- data.table::copy(observed_dt)
  ids <- sort(unique(dt$id))
  sampled_ids <- sample(ids, size = length(ids), replace = TRUE)
  map <- data.table::data.table(.boot_id = seq_along(sampled_ids), .sampled_id = sampled_ids)
  boot <- merge(map, dt, by.x = ".sampled_id", by.y = "id", allow.cartesian = TRUE)
  boot[, id := .boot_id]
  boot[, c(".boot_id", ".sampled_id") := NULL]
  data.table::setorderv(boot, c("id", "t"))
  boot[]
}

bootstrap_one_dataset <- function(observed_dt, family, implementation, model_spec,
                                  K, G = 4L, R = 100L, seed = 20260525L) {
  model_spec <- normalise_model_spec(model_spec)
  point <- run_one_estimation(observed_dt, family = family, spec = model_spec,
                              implementation = implementation, K = K, G = G)
  reps <- vector("list", R)
  for (rr in seq_len(R)) {
    boot_dt <- bootstrap_resample_observed(observed_dt, seed = seed + rr)
    reps[[rr]] <- tryCatch(
      run_one_estimation(boot_dt, family = family, spec = model_spec,
                         implementation = implementation, K = K, G = G),
      error = function(e) data.table::data.table(rd = NA_real_, log_rr = NA_real_, error = conditionMessage(e))
    )
    reps[[rr]][, bootstrap_replicate := rr]
  }
  boot <- data.table::rbindlist(reps, fill = TRUE)
  out <- data.table::data.table(
    family = family,
    implementation = implementation,
    model_spec = model_spec,
    point_rd = point$rd[1],
    robust_se_rd = point$se_rd[1],
    bootstrap_se_rd = stats::sd(boot$rd, na.rm = TRUE),
    point_log_rr = point$log_rr[1],
    robust_se_log_rr = point$se_log_rr[1],
    bootstrap_se_log_rr = stats::sd(boot$log_rr, na.rm = TRUE),
    bootstrap_success = sum(is.finite(boot$rd)),
    bootstrap_R = R
  )
  list(summary = out, bootstrap_raw = boot, point = point)
}

run_example_bootstrap_sensitivity <- function(out_dir = "output_bootstrap_sensitivity",
                                              R = 100L) {
  init_project(out_dir = out_dir, seed = 20260525L)
  observed_baseline <- simulate_observed(
    family = "baseline", n = 5000L, K = 20L, G = 4L,
    beta_treatment = log(0.80), gamma_switch = 0.4,
    seed = 20260601L, grace_regime = "not_applicable"
  )
  observed_grace <- simulate_observed(
    family = "grace", n = 5000L, K = 20L, G = 4L,
    beta_treatment = log(0.80), gamma_switch = 0.4,
    seed = 20260602L, grace_regime = "stable"
  )

  b1 <- bootstrap_one_dataset(observed_baseline, family = "baseline",
                              implementation = "direct_joint_ipw",
                              model_spec = "rich_aligned", K = 20L, G = 4L, R = R,
                              seed = 9001L)
  b2 <- bootstrap_one_dataset(observed_grace, family = "grace",
                              implementation = "cloned_censoring_ipw",
                              model_spec = "rich_aligned", K = 20L, G = 4L, R = R,
                              seed = 10001L)
  summary <- data.table::rbindlist(list(b1$summary, b2$summary), fill = TRUE)
  data.table::fwrite(summary, file.path(out_dir, "bootstrap_sensitivity_summary.csv"))
  data.table::fwrite(b1$bootstrap_raw, file.path(out_dir, "bootstrap_raw_baseline.csv"))
  data.table::fwrite(b2$bootstrap_raw, file.path(out_dir, "bootstrap_raw_grace_stable.csv"))
  summary
}
