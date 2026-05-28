# ============================================================
# 04_run_simulation.R
# Simulation driver
# ============================================================

scenario_regimes_for_family <- function(family, cfg) {
  if (family == "grace") return(cfg$grace_regimes)
  "not_applicable"
}

run_simulation_grid <- function(cfg) {
  init_project(out_dir = cfg$out_dir, seed = cfg$seed)

  truth_list <- list()
  tt_counter <- 0L
  for (fam in cfg$scenario_families) {
    for (regime in scenario_regimes_for_family(fam, cfg)) {
      tt_counter <- tt_counter + 1L
      truth_list[[tt_counter]] <- compute_truth(
        family = fam,
        n_truth = cfg$n_truth,
        K = cfg$K,
        G = cfg$G,
        beta_treatment = cfg$beta_treatment,
        seed = cfg$seed + 1000L + 31L * tt_counter,
        grace_regime = regime
      )
    }
  }
  truth_dt <- data.table::rbindlist(truth_list)
  data.table::fwrite(truth_dt, file.path(cfg$out_dir, "truth_smmr.csv"))

  all_results <- list()
  counter <- 0L

  for (fam in cfg$scenario_families) {
    impls <- implementation_grid(fam, cfg)

    for (regime in scenario_regimes_for_family(fam, cfg)) {
      regime_index <- match(regime, c("not_applicable", cfg$grace_regimes))

      for (gamma in cfg$gamma_values) {
        for (bb in seq_len(cfg$B)) {
          sim_seed <- cfg$seed + 100000L * match(fam, cfg$scenario_families) +
            10000L * regime_index + 1000L * round(gamma * 100) + bb

          observed <- simulate_observed(
            family = fam,
            n = cfg$n,
            K = cfg$K,
            G = cfg$G,
            beta_treatment = cfg$beta_treatment,
            gamma_switch = gamma,
            seed = sim_seed,
            grace_regime = regime
          )

          for (impl in impls) {
            for (spec in cfg$model_specs) {
              est <- tryCatch(
                run_one_estimation(observed, family = fam, spec = spec,
                                   K = cfg$K, implementation = impl, G = cfg$G),
                error = function(e) {
                  data.table::data.table(
                    risk_0 = NA_real_, risk_1 = NA_real_, survival_0 = NA_real_, survival_1 = NA_real_,
                    rd = NA_real_, log_rr = NA_real_, rr = NA_real_, se_rd = NA_real_, se_log_rr = NA_real_,
                    ess = NA_real_, max_weight = NA_real_, p99_weight = NA_real_, n_rows = NA_integer_,
                    n_ids = NA_integer_, implementation = impl, role = implementation_role(impl),
                    hr = NA_real_, log_hr = NA_real_, se_log_hr = NA_real_,
                    error = conditionMessage(e)
                  )
                }
              )

              counter <- counter + 1L
              est[, `:=`(
                replicate = bb,
                family = fam,
                grace_regime = regime,
                gamma_switch = gamma,
                model_spec = spec,
                n = cfg$n,
                K = cfg$K,
                G = cfg$G
              )]
              all_results[[counter]] <- est
            }
          }
        }
      }
    }
  }

  raw <- data.table::rbindlist(all_results, fill = TRUE)
  raw <- merge(raw, truth_dt, by = c("family", "grace_regime"), all.x = TRUE)
  data.table::fwrite(raw, file.path(cfg$out_dir, "raw_smmr.csv"))

  perf <- summarize_operating_characteristics(raw)
  data.table::fwrite(perf, file.path(cfg$out_dir, "perf_smmr.csv"))

  eq <- make_equivalence_table(raw)
  data.table::fwrite(eq, file.path(cfg$out_dir, "equivalence_check_baseline.csv"))

  list(truth = truth_dt, raw = raw, perf = perf, equivalence = eq)
}
