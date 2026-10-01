# ============================================================
# 02_weights_estimators.R
# Weights and fixed-time risk estimators
# ============================================================

censor_formula <- function(spec, data = NULL) {
  spec <- normalise_model_spec(spec)

  # Baseline-distinguishable and grace-period clones need different nuisance
  # histories.  In grace-period clones, compatibility depends on whether the
  # clone had already started the assigned drug and whether the strategy
  # deadline/trigger is active.  These are part of the observed history just
  # before artificial censoring in the current interval and should be available
  # to the censoring model.
  is_grace_clone <- !is.null(data) && all(c("started_before", "required_start_now") %in% names(data))

  if (is_grace_clone) {
    return(switch(
      spec,
      rich_aligned = stats::as.formula(
        "deviation ~ factor(t) + started_before + required_start_now + analysis_strategy * (x1 + x2 + x3 + l0 + l_t + I(l_t^2))"
      ),
      omit_ltv = stats::as.formula(
        "deviation ~ factor(t) + started_before + required_start_now + analysis_strategy * (x1 + x2 + x3 + l0)"
      ),
      baseline_only = stats::as.formula(
        "deviation ~ factor(t) + analysis_strategy + x1 + x2 + x3"
      ),
      minimal = stats::as.formula("deviation ~ factor(t) + analysis_strategy")
    ))
  }

  switch(
    spec,
    rich_aligned = stats::as.formula("deviation ~ factor(t) + analysis_strategy + x1 + x2 + x3 + l0 + l_t + I(l_t^2)"),
    omit_ltv = stats::as.formula("deviation ~ factor(t) + analysis_strategy + x1 + x2 + x3 + l0"),
    baseline_only = stats::as.formula("deviation ~ factor(t) + analysis_strategy + x1 + x2 + x3"),
    minimal = stats::as.formula("deviation ~ factor(t) + analysis_strategy")
  )
}

censor_numerator_formula <- function() {
  stats::as.formula("deviation ~ factor(t) + analysis_strategy")
}

add_baseline_treatment_weights <- function(dt) {
  out <- data.table::copy(dt)
  baseline <- unique(out[, .(id, a0, x1, x2, x3, l0)])
  den_fit <- safe_logit_fit(a0 ~ x1 + x2 + x3 + l0, data = baseline)
  num_fit <- safe_logit_fit(a0 ~ 1, data = baseline)
  baseline[, p_den := pmin(pmax(stats::predict(den_fit, type = "response"), 0.01), 0.99)]
  baseline[, p_num := pmin(pmax(stats::predict(num_fit, type = "response"), 0.01), 0.99)]
  baseline[, sw_treat := ifelse(a0 == 1, p_num / p_den, (1 - p_num) / (1 - p_den))]
  out <- merge(out, baseline[, .(id, sw_treat)], by = "id", all.x = TRUE)
  out[]
}

add_landmark_treatment_weights <- function(dt) {
  out <- data.table::copy(dt)
  baseline <- unique(out[, .(id, analysis_strategy, x1, x2, x3, l0)])
  den_fit <- safe_logit_fit(analysis_strategy ~ x1 + x2 + x3 + l0, data = baseline)
  num_fit <- safe_logit_fit(analysis_strategy ~ 1, data = baseline)
  baseline[, p_den := pmin(pmax(stats::predict(den_fit, type = "response"), 0.01), 0.99)]
  baseline[, p_num := pmin(pmax(stats::predict(num_fit, type = "response"), 0.01), 0.99)]
  baseline[, sw_treat := ifelse(analysis_strategy == 1, p_num / p_den, (1 - p_num) / (1 - p_den))]
  out <- merge(out, baseline[, .(id, sw_treat)], by = "id", all.x = TRUE)
  out[]
}

add_censoring_weights <- function(dt, spec = "rich_aligned", id_col = "id", timing = c("end", "start")) {
  out <- data.table::copy(dt)
  spec <- normalise_model_spec(spec)
  timing <- match.arg(timing)

  # The code distinguishes two discrete-time orderings.
  # end:   outcome is observed during interval t, then artificial censoring/deviation
  #        occurs at the end of t. Outcome models should therefore use censoring
  #        weights accumulated through the start of interval t, i.e. lagged weights.
  # start: artificial censoring/deviation occurs at the start of interval t, before
  #        the interval-t outcome. Outcome rows with deviation == 1 must be excluded,
  #        and kept rows use weights including the probability of remaining compatible
  #        at interval t.

  pred_data <- out[is.finite(deviation)]
  fit_data <- pred_data

  # For end-of-interval censoring, deviation is only meaningful among individuals
  # who remain event-free through the interval. Event rows are not used to fit
  # the deviation model. However, event rows still need the censoring weight
  # accumulated through the start of the event interval. Therefore predictions
  # and lagged cumulative weights are computed for all at-risk rows in pred_data,
  # not only for the model-fitting subset.
  if (timing == "end" && "event" %in% names(fit_data)) {
    fit_data <- fit_data[event == 0]
  }

  if (nrow(fit_data) == 0L || length(unique(fit_data$deviation)) < 2L) {
    out[, sw_cens := 1]
    return(out[])
  }

  den_fit <- safe_logit_fit(censor_formula(spec, data = fit_data), data = fit_data)
  num_fit <- safe_logit_fit(censor_numerator_formula(), data = fit_data)

  pred_data[, p_den_dev := pmin(pmax(stats::predict(den_fit, newdata = pred_data, type = "response"), 0.001), 0.999)]
  pred_data[, p_num_dev := pmin(pmax(stats::predict(num_fit, newdata = pred_data, type = "response"), 0.001), 0.999)]
  pred_data[, p_den_surv := 1 - p_den_dev]
  pred_data[, p_num_surv := 1 - p_num_dev]

  data.table::setorderv(pred_data, c(id_col, "t"))
  pred_data[, sw_cens_full := cumprod(p_num_surv / p_den_surv), by = id_col]

  if (timing == "end") {
    pred_data[, sw_cens := data.table::shift(sw_cens_full, fill = 1), by = id_col]
  } else {
    pred_data[, sw_cens := sw_cens_full]
  }

  out <- merge(out, pred_data[, c(id_col, "t", "sw_cens"), with = FALSE],
               by = c(id_col, "t"), all.x = TRUE)
  out[, sw_cens := ifelse(is.na(sw_cens), 1, sw_cens)]
  out[]
}

prepare_weighted_analysis <- function(dt, family, spec = "rich_aligned", implementation = NULL, G = 4L) {
  family <- match.arg(family, c("baseline", "grace"))
  spec <- normalise_model_spec(spec)

  if (is.null(implementation)) {
    implementation <- ifelse(family == "baseline", "direct_joint_ipw", "cloned_censoring_ipw")
  }

  if (family == "baseline" && implementation == "direct_joint_ipw") {
    dat <- create_baseline_analysis_data(dt)
    dat <- add_baseline_treatment_weights(dat)
    dat <- add_censoring_weights(dat, spec = spec, id_col = "id", timing = "end")
    dat[, weight := sw_treat * sw_cens]
    impl_role <- implementation_role(implementation)
    dat[, role := impl_role]
    return(dat[])
  }

  if (family == "baseline" && implementation == "cloned_redundant_ipw") {
    dat <- create_baseline_redundant_clones(dt)
    dat <- add_baseline_treatment_weights(dat)
    dat <- add_censoring_weights(dat, spec = spec, id_col = "clone_id", timing = "end")
    dat[, weight := sw_treat * sw_cens]
    impl_role <- implementation_role(implementation)
    dat[, role := impl_role]
    return(dat[])
  }

  if (family == "grace" && implementation == "cloned_censoring_ipw") {
    dat <- create_grace_clones(dt, G = G)
    dat <- add_censoring_weights(dat, spec = spec, id_col = "clone_id", timing = "start")
    dat <- dat[outcome_eligible == TRUE]
    dat[, weight := sw_cens]
    impl_role <- implementation_role(implementation)
    dat[, role := impl_role]
    return(dat[])
  }

  if (family == "grace" && implementation == "landmark_classified_negative_control") {
    dat <- create_grace_landmark_negative_control(dt, G = G)
    dat <- add_landmark_treatment_weights(dat)
    dat[, sw_cens := 1]
    dat[, weight := sw_treat]
    impl_role <- implementation_role(implementation)
    dat[, role := impl_role]
    return(dat[])
  }

  stop("Unsupported family/implementation combination: ", family, " / ", implementation)
}

risk_gradient <- function(fit, strategy_value, K) {
  grid <- data.frame(
    analysis_strategy = strategy_value,
    t = seq_len(K)
  )
  grid$analysis_strategy <- as.integer(grid$analysis_strategy)
  xmat <- stats::model.matrix(stats::delete.response(stats::terms(fit)), data = grid)
  beta <- stats::coef(fit)
  # Align columns in case glm dropped levels.
  xfull <- matrix(0, nrow = nrow(xmat), ncol = length(beta),
                  dimnames = list(NULL, names(beta)))
  common <- intersect(colnames(xmat), names(beta))
  xfull[, common] <- xmat[, common, drop = FALSE]
  eta <- as.vector(xfull %*% beta)
  p <- expit(eta)
  surv <- prod(1 - p)
  risk <- 1 - surv
  grad <- as.vector(surv * colSums(xfull * p))
  list(risk = risk, survival = surv, grad = grad, hazards = p)
}

estimate_fixed_time_risk <- function(dat, K, use_cluster_robust = TRUE) {
  work <- data.table::copy(dat)
  work <- work[is.finite(weight) & weight > 0]
  work[, analysis_strategy := as.integer(analysis_strategy)]
  work[, event := as.integer(event)]

  # Marginal pooled-logit hazards by strategy and interval.
  # The robust sandwich covariance used below treats weights as fixed.
  # Use R/09_bootstrap_sensitivity.R for a supplemental nonparametric
  # bootstrap that re-estimates nuisance weights within bootstrap samples.
  # Use an explicitly named analysis weight column. Passing weights = weight
  # can be fragile because glm/model.frame may resolve the symbol incorrectly
  # in some environments.
  work[, .analysis_weight__ := as.numeric(weight)]
  # Saturate the marginal interval hazards by strategy and interval.
  # This avoids imposing a constant discrete-time hazard ratio when the primary
  # estimands are fixed-time risks, risk differences, and risk ratios.
  fit <- stats::glm(event ~ factor(t) * analysis_strategy,
                    family = stats::binomial(),
                    weights = .analysis_weight__,
                    data = work,
                    control = stats::glm.control(maxit = 50))

  vmat <- stats::vcov(fit)
  if (use_cluster_robust && has_optional("sandwich")) {
    # Cluster on original individual, not clone_id. This preserves within-person
    # dependence between cloned records in CCW analyses.
    cluster_var <- work$id
    vmat <- tryCatch(
      sandwich::vcovCL(fit, cluster = cluster_var),
      error = function(e) stats::vcov(fit)
    )
  }

  r0 <- risk_gradient(fit, strategy_value = 0, K = K)
  r1 <- risk_gradient(fit, strategy_value = 1, K = K)

  rd <- r1$risk - r0$risk
  rr <- r1$risk / r0$risk
  log_rr <- log(rr)

  grad_rd <- r1$grad - r0$grad
  grad_log_rr <- r1$grad / pmax(r1$risk, 1e-8) - r0$grad / pmax(r0$risk, 1e-8)

  se_rd <- sqrt(as.numeric(t(grad_rd) %*% vmat %*% grad_rd))
  se_log_rr <- sqrt(as.numeric(t(grad_log_rr) %*% vmat %*% grad_log_rr))

  data.table::data.table(
    risk_0 = r0$risk,
    risk_1 = r1$risk,
    survival_0 = r0$survival,
    survival_1 = r1$survival,
    rd = rd,
    log_rr = log_rr,
    rr = rr,
    se_rd = se_rd,
    se_log_rr = se_log_rr,
    ess = kish_ess(work$weight),
    max_weight = max(work$weight, na.rm = TRUE),
    p99_weight = as.numeric(stats::quantile(work$weight, 0.99, na.rm = TRUE)),
    n_rows = nrow(work),
    n_ids = data.table::uniqueN(work$id)
  )
}

estimate_secondary_hr <- function(dat) {
  work <- data.table::copy(dat)
  work <- work[is.finite(weight) & weight > 0]
  work[, analysis_strategy := as.integer(analysis_strategy)]
  work[, .analysis_weight__ := as.numeric(weight)]

  # Discrete interval start-stop representation.
  work[, start := t - 1]
  work[, stop := t]

  fit <- tryCatch(
    survival::coxph(survival::Surv(start, stop, event) ~ analysis_strategy,
                    data = work, weights = .analysis_weight__, robust = TRUE,
                    cluster = id),
    error = function(e) NULL
  )

  if (is.null(fit)) {
    return(data.table::data.table(hr = NA_real_, log_hr = NA_real_, se_log_hr = NA_real_))
  }

  beta <- stats::coef(fit)["analysis_strategy"]
  se <- sqrt(diag(stats::vcov(fit)))["analysis_strategy"]
  data.table::data.table(hr = exp(beta), log_hr = beta, se_log_hr = se)
}

run_one_estimation <- function(observed_dt, family, spec, K, implementation = NULL, G = 4L) {
  dat <- prepare_weighted_analysis(observed_dt, family = family, spec = spec,
                                   implementation = implementation, G = G)
  analysis_K <- ifelse(implementation == "landmark_classified_negative_control", K - G, K)
  risk <- estimate_fixed_time_risk(dat, K = analysis_K)
  hr <- estimate_secondary_hr(dat)
  risk[, `:=`(
    implementation = unique(dat$implementation)[1],
    role = unique(dat$role)[1]
  )]
  cbind(risk, hr)
}

