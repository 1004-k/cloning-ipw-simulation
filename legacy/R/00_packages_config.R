# ============================================================
# 00_packages_config.R
# Shared package loading and simulation configuration
# ============================================================

required_packages <- c("data.table", "survival")
optional_packages <- c("sandwich")

valid_model_specs <- c("rich_aligned", "omit_ltv", "baseline_only", "minimal")

normalise_model_spec <- function(spec) {
  # Backward compatibility: earlier package versions used "correct".
  # We avoid that label in outputs because the fitted nuisance model is a
  # correctly aligned rich model, not an oracle representation of the full DGM.
  spec <- ifelse(spec == "correct", "rich_aligned", spec)
  match.arg(spec, valid_model_specs)
}

normalise_model_specs <- function(specs) {
  vapply(specs, normalise_model_spec, character(1))
}

load_required_packages <- function() {
  for (pkg in required_packages) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      install.packages(pkg)
    }
    suppressPackageStartupMessages(library(pkg, character.only = TRUE))
  }
  invisible(TRUE)
}

has_optional <- function(pkg) {
  requireNamespace(pkg, quietly = TRUE)
}

make_config <- function(
    seed = 20260525L,
    n = 50000L,
    B = 500L,
    K = 20L,
    G = 4L,
    n_truth = 1000000L,
    beta_treatment = log(0.80),
    gamma_values = c(0.0, 0.4, 0.8),
    scenario_families = c("baseline", "grace"),
    grace_regimes = c("stable", "stress"),
    model_specs = c("rich_aligned", "omit_ltv", "baseline_only", "minimal"),
    implementations = c("recommended", "equivalence"),
    include_negative_controls = FALSE,
    out_dir = "output"
) {
  list(
    seed = as.integer(seed),
    n = as.integer(n),
    B = as.integer(B),
    K = as.integer(K),
    G = as.integer(G),
    n_truth = as.integer(n_truth),
    beta_treatment = beta_treatment,
    gamma_values = gamma_values,
    scenario_families = scenario_families,
    grace_regimes = grace_regimes,
    model_specs = normalise_model_specs(model_specs),
    implementations = implementations,
    include_negative_controls = isTRUE(include_negative_controls),
    out_dir = out_dir
  )
}

implementation_grid <- function(family, cfg) {
  family <- match.arg(family, c("baseline", "grace"))

  if (family == "baseline") {
    out <- c("direct_joint_ipw")
    if ("equivalence" %in% cfg$implementations) {
      out <- c(out, "cloned_redundant_ipw")
    }
    return(out)
  }

  out <- c("cloned_censoring_ipw")
  if (isTRUE(cfg$include_negative_controls)) {
    out <- c(out, "landmark_classified_negative_control")
  }
  out
}

implementation_role <- function(implementation) {
  switch(
    implementation,
    direct_joint_ipw = "recommended_for_baseline_distinguishable_strategies",
    cloned_redundant_ipw = "equivalence_check_not_recommended_as_primary",
    cloned_censoring_ipw = "recommended_for_grace_period_or_non_distinguishable_strategies",
    landmark_classified_negative_control = "didactic_negative_control_not_target_estimand",
    "unspecified"
  )
}

init_project <- function(out_dir = "output", seed = 20260525L) {
  if (!dir.exists("R")) {
    stop("Run from the project root, where the R folder is located.")
  }
  load_required_packages()
  set.seed(seed)
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  invisible(TRUE)
}

expit <- function(x) {
  1 / (1 + exp(-x))
}

safe_logit_fit <- function(formula, data, weights = NULL) {
  # Important: do not pass weights = weights when weights is NULL.
  # In some R/model.frame environments, the symbol can be resolved to
  # stats::weights(), producing: invalid type (closure) for variable '(weights)'.
  if (is.null(weights)) {
    fit <- stats::glm(
      formula = formula,
      data = data,
      family = stats::binomial(),
      control = stats::glm.control(maxit = 50)
    )
  } else {
    data <- data.table::copy(data)
    data[, .analysis_weight__ := as.numeric(weights)]
    fit <- stats::glm(
      formula = formula,
      data = data,
      family = stats::binomial(),
      weights = .analysis_weight__,
      control = stats::glm.control(maxit = 50)
    )
  }
  fit
}

kish_ess <- function(w) {
  w <- w[is.finite(w) & !is.na(w)]
  if (length(w) == 0L || sum(w^2) == 0) return(NA_real_)
  sum(w)^2 / sum(w^2)
}

