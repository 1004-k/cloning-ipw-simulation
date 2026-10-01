# Grace-period analyses built on the frozen data-generating and estimation code
# of the original analysis (legacy/R). The data-generating mechanism is not
# modified; this file adds the phase-specific and known-probability compatibility
# models, a saturated weighted-hazard estimator and the replicate driver.

stopifnot(requireNamespace("sandwich", quietly = TRUE))
for (legacy_file in c("legacy/R/00_packages_config.R",
                      "legacy/R/01_dgm.R",
                      "legacy/R/02_weights_estimators.R")) {
  if (!file.exists(legacy_file)) {
    stop("Frozen original code not found: ", legacy_file, call. = FALSE)
  }
  source(legacy_file)
}
rm(legacy_file)
source("R/fast_compatibility.R")

# Decision phase is defined before the current action: post-initiation
# continuation, a required start (active trigger or deadline), or an optional start.
add_phase <- function(d) {
  d[, phase := fifelse(started_before, "post_start",
                fifelse(required_start_now == 1L, "required_start", "optional_start"))]
  d
}

# Generating probability of becoming incompatible at the current decision.
oracle_deviation <- function(d, gamma, K = 20L) {
  if (unique(d$grace_regime) == "stable") {
    p <- plogis(-1.35 + .45 * d$l_t + .15 * d$x3 + .08 * d$t)
    q <- plogis(-.05 + .30 * d$x1 + .15 * d$x2 + .15 * d$l_t)
  } else {
    p <- plogis(-2.10 + .65 * d$l_t + .20 * d$x3 + .10 * d$t)
    q <- plogis(-.10 + .50 * d$x1 + .25 * d$x2 + .25 * d$l_t)
  }
  qg <- ifelse(d$analysis_strategy == 1L, q, 1 - q)
  ps <- plogis(-4 + gamma * d$l_t + .20 * d$x3 + .15 * d$t / K)
  pd <- plogis(-4.25 + .25 * d$l_t + .15 * d$x2)
  ifelse(d$started_before, ps + pd - ps * pd,
         ifelse(d$required_start_now == 1L, 1 - p * qg, p * (1 - qg)))
}

# Numerator and denominator deviation probabilities for one compatibility model.
fit_probabilities <- function(d, spec, gamma, K = 20L, frequency = NULL) {
  fit_one <- function(z, formula) {
    if (isTRUE(getOption("ccw.fast_logit", FALSE))) {
      X <- model.matrix(formula, z)
      freq <- if (is.null(frequency)) rep(1, nrow(z)) else frequency[z$id]
      b <- rep(0, ncol(X))
      b[1] <- qlogis(weighted.mean(z$deviation, freq))
      f <- ccw_logit(X, as.numeric(z$deviation), freq, b)
      if (!f$converged) stop("Fast nuisance fit did not converge")
      return(as.numeric(f$fitted.values))
    }
    f <- safe_logit_fit(formula, z,
                        weights = if (is.null(frequency)) NULL else frequency[z$id])
    if (!f$converged) stop("Nuisance fit did not converge")
    as.numeric(fitted(f))
  }
  numerator <- fit_one(d, censor_numerator_formula())
  if (spec == "oracle") {
    denominator <- oracle_deviation(d, gamma, K)
  } else if (spec == "phase_specific") {
    denominator <- numeric(nrow(d))
    for (ph in unique(d$phase)) {
      ix <- which(d$phase == ph)
      z <- d[ix]
      f <- if (uniqueN(z$t) > 1L) {
        deviation ~ factor(t) + analysis_strategy * (x1 + x2 + x3 + l0 + l_t + I(l_t^2))
      } else {
        deviation ~ analysis_strategy * (x1 + x2 + x3 + l0 + l_t + I(l_t^2))
      }
      denominator[ix] <- fit_one(z, f)
    }
  } else {
    denominator <- fit_one(d, censor_formula(spec, d))
  }
  list(den = denominator, num = numerator)
}

# Cumulative stabilized compatibility weights for outcome-eligible rows.
weighted_rows <- function(d, probabilities, bound = .001, frequency = NULL) {
  z <- d[, .(id, clone_id, analysis_strategy, t, event, outcome_eligible)]
  clamp <- function(p) pmin(1 - bound, pmax(bound, p))
  z[, weight := clamp(1 - probabilities$num) / clamp(1 - probabilities$den)]
  z[, weight := cumprod(weight), by = clone_id]
  z <- z[outcome_eligible == TRUE]
  if (!is.null(frequency)) z[, weight := weight * frequency[id]]
  z[weight > 0]
}

# Saturated weighted hazards, fixed-time risks and cluster-HC0 standard errors
# from the influence functions. The independent unit is the original
# individual, including both strategy records.
fast_risk <- function(z, K = 20L, need_se = TRUE) {
  h <- z[, .(D = sum(weight), Y = sum(weight * event)), by = .(analysis_strategy, t)]
  setorder(h, analysis_strategy, t)
  if (nrow(h) != 2L * K || any(h$D <= 0)) stop("Empty arm-time risk set")
  h[, hazard := Y / D]
  r <- h[, .(survival = prod(1 - hazard)), by = analysis_strategy]
  r[, risk := 1 - survival]
  out <- data.table(risk_0 = r$risk[1], risk_1 = r$risk[2], rd = diff(r$risk),
                    rr = r$risk[2] / r$risk[1], log_rr = log(r$risk[2] / r$risk[1]))
  if (need_se) {
    zz <- merge(z, h, by = c("analysis_strategy", "t"), sort = FALSE)
    zz[, influence := r$survival[analysis_strategy + 1L] * weight * (event - hazard) /
         (D * (1 - hazard))]
    u <- zz[, .(influence = sum(influence)), by = .(id, analysis_strategy)]
    uu <- dcast(u, id ~ analysis_strategy, value.var = "influence", fill = 0)
    m <- nrow(uu)
    V <- crossprod(as.matrix(uu[, c("0", "1"), with = FALSE])) * m / (m - 1)
    grad <- c(-1 / r$risk[1], 1 / r$risk[2])
    out[, `:=`(se_risk_0 = sqrt(V[1, 1]), se_risk_1 = sqrt(V[2, 2]),
               se_rd = sqrt(V[1, 1] + V[2, 2] - 2 * V[1, 2]),
               se_log_rr = sqrt(sum(V * outer(grad, grad))))]
  }
  out[, `:=`(ess = kish_ess(z$weight), p99_weight = as.numeric(quantile(z$weight, .99)),
             max_weight = max(z$weight), n_rows = nrow(z), n_ids = uniqueN(z$id))]
  out
}

# One main-grid replicate: generate a cohort, clone it, fit each compatibility
# model and estimate risks under the default and sensitivity bounds.
run_revision_rep <- function(regime, gamma, replicate, n = 50000L, K = 20L, G = 4L,
                             specs = c("rich_aligned", "phase_specific", "oracle"),
                             sensitivity = FALSE, verify = FALSE) {
  seed <- 20260525L + 200000L +
    10000L * match(regime, c("not_applicable", "stable", "stress")) +
    1000L * round(gamma * 100) + replicate
  observed <- simulate_grace_observed(n, K, G, gamma_switch = gamma, seed = seed,
                                      positivity_regime = regime)
  d <- add_phase(create_grace_clones(observed, G))
  ans <- list(); clips <- list(); risksets <- list(); j <- 0L
  for (spec in specs) {
    pr <- fit_probabilities(d, spec, gamma, K)
    clips[[spec]] <- d[, .(n = .N,
                           den_clipped = sum(pr$den[.I] < .001 | pr$den[.I] > .999),
                           num_clipped = sum(pr$num[.I] < .001 | pr$num[.I] > .999)),
                       by = .(analysis_strategy, phase, t)]
    clips[[spec]][, model_spec := spec]
    for (bound in if (sensitivity) c(.001, 0, .005) else .001) {
      z <- weighted_rows(d, pr, bound)
      result <- fast_risk(z, K)
      if (verify && spec == "rich_aligned" && bound == .001) {
        ref <- suppressWarnings(estimate_fixed_time_risk(z, K))
        stopifnot(max(abs(unlist(result[, .(risk_0, risk_1, rd, se_rd, se_log_rr)]) -
                          unlist(ref[, .(risk_0, risk_1, rd, se_rd, se_log_rr)]))) < 1e-7)
      }
      result[, `:=`(model_spec = spec, bound = bound)]
      j <- j + 1L
      ans[[j]] <- result
      if (bound == .001) {
        risksets[[spec]] <- z[, .(n_risk = uniqueN(id), ess = kish_ess(weight),
                                  relative_ess = kish_ess(weight) / .N,
                                  max_weight = max(weight),
                                  p99_weight = as.numeric(quantile(weight, .99))),
                              by = .(analysis_strategy, t)]
        risksets[[spec]][, model_spec := spec]
      }
    }
  }
  decorate <- function(x) {
    x[, `:=`(grace_regime = regime, gamma_switch = gamma, replicate = replicate,
             n = n, K = K, G = G, seed = seed)]
    x
  }
  list(estimates = decorate(rbindlist(ans)), clipping = decorate(rbindlist(clips)),
       risksets = decorate(rbindlist(risksets)))
}
