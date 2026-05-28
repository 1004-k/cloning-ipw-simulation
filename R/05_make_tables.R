# ============================================================
# 05_make_tables.R
# Summaries for analysis tables
# ============================================================

safe_mean <- function(x) {
  x <- x[is.finite(x)]
  if (!length(x)) return(NA_real_)
  mean(x)
}

safe_median <- function(x) {
  x <- x[is.finite(x)]
  if (!length(x)) return(NA_real_)
  stats::median(x)
}

safe_rmse <- function(x) {
  x <- x[is.finite(x)]
  if (!length(x)) return(NA_real_)
  sqrt(mean(x^2))
}

safe_coverage <- function(lo, hi, truth) {
  # `truth` is often a grouping variable in data.table. Within a group it may be
  # represented as a length-1 vector, whereas lo/hi have one value per replicate.
  # Indexing truth[ok] with a longer logical vector can introduce NA values and
  # make coverage NA even when all intervals are finite. Use a scalar truth.
  truth_scalar <- truth[is.finite(truth)][1]
  if (!is.finite(truth_scalar)) return(NA_real_)
  ok <- is.finite(lo) & is.finite(hi)
  if (!any(ok)) return(NA_real_)
  mean(lo[ok] <= truth_scalar & truth_scalar <= hi[ok])
}

scenario_result_role <- function(family, grace_regime, implementation) {
  ifelse(implementation == "cloned_redundant_ipw", "equivalence_check",
         ifelse(grace_regime == "stress", "secondary_positivity_stress", "primary"))
}

summarize_operating_characteristics <- function(raw) {
  dt <- data.table::copy(raw)
  z <- stats::qnorm(0.975)

  dt[, rd_lo := rd - z * se_rd]
  dt[, rd_hi := rd + z * se_rd]
  dt[, lrr_lo := log_rr - z * se_log_rr]
  dt[, lrr_hi := log_rr + z * se_log_rr]

  out <- dt[, .(
    mean_risk_0 = safe_mean(risk_0),
    mean_risk_1 = safe_mean(risk_1),
    mean_rd = safe_mean(rd),
    bias_rd = safe_mean(rd - truth_rd),
    rmse_rd = safe_rmse(rd - truth_rd),
    coverage_rd = safe_coverage(rd_lo, rd_hi, truth_rd),
    mean_rr = safe_mean(rr),
    bias_log_rr = safe_mean(log_rr - truth_log_rr),
    rmse_log_rr = safe_rmse(log_rr - truth_log_rr),
    coverage_log_rr = safe_coverage(lrr_lo, lrr_hi, truth_log_rr),
    median_ess = safe_median(ess),
    median_p99_weight = safe_median(p99_weight),
    median_max_weight = safe_median(max_weight),
    n_success = sum(is.finite(rd) & is.finite(se_rd))
  ), by = .(family, grace_regime, implementation, role, gamma_switch, model_spec, n, K, G, truth_rd, truth_rr)]
  out[, result_role := scenario_result_role(family, grace_regime, implementation)]
  out[]
}

make_manuscript_table_primary <- function(perf) {
  # Primary table: recommended implementation only, excluding
  # redundant-clone equivalence checks and positivity-stress scenarios.
  dd <- perf[result_role == "primary" & implementation != "cloned_redundant_ipw"]
  dd[, .(
    family,
    grace_regime,
    implementation,
    role,
    result_role,
    gamma_switch,
    model_spec,
    truth_rd = round(truth_rd, 4),
    mean_rd = round(mean_rd, 4),
    bias_rd = round(bias_rd, 4),
    rmse_rd = round(rmse_rd, 4),
    coverage_rd = round(coverage_rd, 3),
    median_ess = round(median_ess, 0),
    median_p99_weight = round(median_p99_weight, 2)
  )]
}


make_manuscript_table_stress <- function(perf) {
  dd <- perf[result_role == "secondary_positivity_stress"]
  dd[, .(
    family, grace_regime, implementation, role, result_role, gamma_switch, model_spec,
    truth_rd = round(truth_rd, 4),
    mean_rd = round(mean_rd, 4),
    bias_rd = round(bias_rd, 4),
    rmse_rd = round(rmse_rd, 4),
    coverage_rd = round(coverage_rd, 3),
    median_ess = round(median_ess, 0),
    median_p99_weight = round(median_p99_weight, 2),
    median_max_weight = round(median_max_weight, 2)
  )]
}

make_model_specification_table <- function() {
  data.table::data.table(
    model_spec = c("rich_aligned", "omit_ltv", "baseline_only", "minimal"),
    interpretation = c(
      "Rich measured-history model aligned with the observed deviation process; not an oracle true model",
      "Omits current time-varying prognosis",
      "Includes baseline covariates but no time-varying prognosis or grace-compatibility history",
      "Includes only time and assigned strategy; approximates little or no adjustment for informative deviation"
    ),
    manuscript_warning = c(
      "Describe as rich/aligned, not simply correct",
      "Sensitivity to omitted time-varying prognosis",
      "Sensitivity to baseline-only nuisance adjustment",
      "Stability of weights does not imply validity"
    )
  )
}

make_decision_taxonomy_table <- function() {
  data.table::data.table(
    setting = c(
      "Treatment A versus B assigned or initiated at time zero",
      "Sustained use after observed initiation",
      "Grace-period initiation where multiple strategies remain compatible at time zero",
      "Confirmation/refill within a prespecified window",
      "Repeated eligibility over calendar time"
    ),
    distinguishable_at_time_zero = c("Yes", "Usually yes", "No", "Often no if eligibility precedes confirmation", "Not a single-baseline problem"),
    recommended_implementation = c(
      "Direct joint treatment-and-censoring IPW",
      "Direct artificial-censoring IPW, with treatment weighting if treatment is observational",
      "Cloned-data artificial-censoring IPW",
      "Specify as a sustained strategy from initiation; use direct or cloned-data IPW depending on compatibility structure",
      "Sequential target-trial emulation, possibly with cloning within each trial"
    ),
    key_warning = c(
      "Cloning is usually redundant and should not be presented as a superior estimator",
      "Cloning does not solve confounding, positivity, or model misspecification",
      "Cloning represents multiple initial compatibility; it does not fix nuisance-model failures",
      "Do not shift time zero to confirmation unless the estimand is explicitly among early persisters",
      "Do not confuse repeated trials with a simple clone-censor-weight analysis"
    )
  )
}

make_equivalence_table <- function(raw) {
  dt <- data.table::copy(raw)
  base <- dt[family == "baseline" & implementation %in% c("direct_joint_ipw", "cloned_redundant_ipw")]
  if (nrow(base) == 0L) return(data.table::data.table())
  wide <- data.table::dcast(
    base,
    replicate + grace_regime + gamma_switch + model_spec ~ implementation,
    value.var = c("rd", "log_rr", "ess", "p99_weight")
  )
  safe_max <- function(x) {
    x <- x[is.finite(x)]
    if (!length(x)) return(NA_real_)
    max(x)
  }
  wide[, .(
    mean_abs_rd_difference = safe_mean(abs(rd_direct_joint_ipw - rd_cloned_redundant_ipw)),
    max_abs_rd_difference = safe_max(abs(rd_direct_joint_ipw - rd_cloned_redundant_ipw)),
    mean_abs_logrr_difference = safe_mean(abs(log_rr_direct_joint_ipw - log_rr_cloned_redundant_ipw)),
    mean_ess_direct = safe_mean(ess_direct_joint_ipw),
    mean_ess_redundant_clone = safe_mean(ess_cloned_redundant_ipw)
  ), by = .(grace_regime, gamma_switch, model_spec)]
}
