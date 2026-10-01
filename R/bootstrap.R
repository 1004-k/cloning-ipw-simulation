# Subject bootstrap with refitted phase-specific denominator models.
# Requires R/revision_analysis.R and a loaded logistic solver.

# Design matrices and starting values for each decision phase, plus the indices
# needed to rebuild cumulative weights and arm-time risk sets in every resample.
prepare_bootstrap <- function(d, n, K = 20L) {
  fits <- list()
  for (ph in unique(d$phase)) {
    ix <- which(d$phase == ph)
    z <- d[ix]
    formula <- if (uniqueN(z$t) > 1L) {
      deviation ~ factor(t) + analysis_strategy * (x1 + x2 + x3 + l0 + l_t + I(l_t^2))
    } else {
      deviation ~ analysis_strategy * (x1 + x2 + x3 + l0 + l_t + I(l_t^2))
    }
    X <- model.matrix(formula, z)
    y <- as.numeric(z$deviation)
    b <- rep(0, ncol(X))
    b[1] <- qlogis(mean(y))
    f <- ccw_logit(X, y, rep(1, length(y)), b)
    stopifnot(f$converged)
    fits[[ph]] <- list(ix = ix, X = X, y = y, id = z$id, b = f$coefficients)
  }
  # Time-and-arm-only numerator factors cancel exactly from each saturated
  # hazard, so only the denominator models are re-estimated in each resample.
  group <- rleid(d$clone_id)
  starts <- which(!duplicated(group))
  before <- starts - 1L
  eligible <- which(d$outcome_eligible)
  list(fits = fits, id = d$id, eligible = eligible, group = group, before = before,
       cell = d$analysis_strategy[eligible] * K + d$t[eligible],
       y = d$event[eligible], n = n, K = K)
}

# Point estimates for one resample, given subject multiplicities.
bootstrap_point <- function(cache, frequency) {
  den <- numeric(length(cache$id))
  fallback_count <- 0L
  for (f in cache$fits) {
    fit <- ccw_logit(f$X, f$y, as.numeric(frequency[f$id]), f$b)
    if (!fit$converged) {
      # The Newton solver also requires stable coefficients, which can fail at a
      # separated likelihood after the probabilities have stabilized. glm.fit
      # uses deviance convergence for the same unpenalized model.
      fit <- suppressWarnings(glm.fit(f$X, f$y, weights = as.numeric(frequency[f$id]),
                                      start = f$b, family = binomial(),
                                      control = glm.control(maxit = 200, epsilon = 1e-10)))
      if (!fit$converged) stop("Reference bootstrap optimizer did not converge")
      fallback_count <- fallback_count + 1L
    }
    den[f$ix] <- fit$fitted.values
  }
  csum <- cumsum(-log1p(-pmin(.999, pmax(.001, den))))
  prior <- c(0, csum)[cache$before + 1L]
  w <- exp(csum - prior[cache$group])[cache$eligible] * frequency[cache$id[cache$eligible]]
  D <- rowsum(w, cache$cell, reorder = TRUE)[, 1]
  Y <- rowsum(w * cache$y, cache$cell, reorder = TRUE)[, 1]
  if (length(D) != 2L * cache$K || any(D <= 0)) stop("Empty bootstrap risk set")
  risks <- 1 - apply(matrix(1 - Y / D, ncol = 2), 2, prod)
  result <- c(risk_0 = risks[1], risk_1 = risks[2], rd = diff(risks))
  attr(result, "reference_optimizer_fits") <- fallback_count
  result
}

# One outer cohort: fixed-weight estimate plus R refitted bootstrap resamples.
run_bootstrap <- function(regime, outer, n = 5000L, R = 200L) {
  seed <- 30260923L + 100000L * match(regime, c("stable", "stress")) + outer
  obs <- simulate_grace_observed(n, 20, 4, gamma_switch = .8, seed = seed,
                                 positivity_regime = regime)
  d <- add_phase(create_grace_clones(obs))
  cache <- prepare_bootstrap(d, n)
  pr <- fit_probabilities(d, "phase_specific", .8)
  original <- fast_risk(weighted_rows(d, pr), 20)
  point <- bootstrap_point(cache, rep(1, n))
  stopifnot(max(abs(point - unlist(original[, .(risk_0, risk_1, rd)]))) < 1e-7)
  set.seed(seed + 10000000L)
  draws <- matrix(NA_real_, 3L, R)
  fallbacks <- integer(R)
  for (b in seq_len(R)) {
    point <- bootstrap_point(cache, tabulate(sample.int(n, n, replace = TRUE), nbins = n))
    draws[, b] <- point
    fallbacks[b] <- attr(point, "reference_optimizer_fits")
  }
  original[, `:=`(bootstrap_se_risk_0 = sd(draws[1, ]), bootstrap_se_risk_1 = sd(draws[2, ]),
                  bootstrap_se_rd = sd(draws[3, ]), grace_regime = regime, gamma_switch = .8,
                  outer = outer, n = n, R = R, seed = seed,
                  reference_optimizer_fits = sum(fallbacks))]
  list(summary = original, draws = draws, reference_optimizer_fits_by_resample = fallbacks)
}

bootstrap_path <- function(regime, n, outer, R) {
  sprintf("results/bootstrap/%s_n%d_outer%03d_R%d.rds", regime, n, outer, R)
}
