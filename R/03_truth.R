# ============================================================
# 03_truth.R
# Monte Carlo truth under target strategies
# ============================================================

simulate_truth_baseline <- function(
    n,
    K,
    strategy,
    beta_treatment = log(0.80),
    seed = NULL
) {
  if (!is.null(seed)) set.seed(seed)

  x1 <- rnorm(n)
  x2 <- rbinom(n, 1, 0.45)
  l0 <- 0.6 * x1 + 0.5 * x2 + rnorm(n)
  current_l <- l0
  current_a <- rep(strategy, n)
  alive <- rep(TRUE, n)

  for (tt in seq_len(K)) {
    current_l <- 0.65 * current_l + 0.30 * current_a + 0.25 * x1 +
      0.20 * x2 + rnorm(n, 0, 0.8)
    p_y <- expit(-4.25 + 0.035 * tt + beta_treatment * current_a +
                   0.75 * current_l + 0.25 * x1 + 0.35 * x2)
    y <- rbinom(n, 1, p_y) * as.integer(alive)
    alive <- alive & (y == 0)
  }

  mean(!alive)
}

simulate_truth_grace <- function(
    n,
    K,
    G = 4L,
    strategy,
    beta_treatment = log(0.80),
    seed = NULL,
    threshold_l = NULL,
    positivity_regime = c("stable", "stress")
) {
  if (!is.null(seed)) set.seed(seed)
  positivity_regime <- match.arg(positivity_regime)
  if (is.null(threshold_l)) {
    threshold_l <- ifelse(positivity_regime == "stable", 0.50, 0.25)
  }

  # Truth for the grace-period family must match the clone-compatibility rule.
  # The target strategy is a permissive sustained strategy:
  #   - remain untreated before initiation;
  #   - initiation may occur earlier than the deadline according to the same
  #     natural timing process used in the observed data;
  #   - when initiation occurs, the drug is set to the assigned strategy;
  #   - if the risk-trigger/deadline is reached before natural initiation,
  #     initiation is forced to the assigned strategy;
  #   - after initiation, treatment is sustained.
  # This aligns the target parameter with create_grace_clones(), where early
  # compatible initiation is allowed but wrong-drug initiation, failure to start
  # by the deadline, and post-start switching/stopping are deviations.

  x1 <- rnorm(n)
  x2 <- rbinom(n, 1, 0.45)
  x3 <- rnorm(n)
  l0 <- 0.6 * x1 + 0.5 * x2 + rnorm(n)
  current_l <- l0
  current_a <- rep(0L, n)       # untreated before strategy-compatible initiation
  started <- rep(FALSE, n)
  alive <- rep(TRUE, n)

  for (tt in seq_len(K)) {
    current_l <- 0.65 * current_l + 0.25 * current_a + 0.25 * x1 +
      0.20 * x2 + rnorm(n, 0, 0.8)

    can_start <- alive & !started & tt <= G
    if (positivity_regime == "stable") {
      p_start <- expit(-1.35 + 0.45 * current_l + 0.15 * x3 + 0.08 * tt)
    } else {
      p_start <- expit(-2.10 + 0.65 * current_l + 0.20 * x3 + 0.10 * tt)
    }
    natural_start <- rbinom(n, 1, p_start) == 1
    forced_start <- alive & !started & tt <= G & (current_l > threshold_l | tt == G)
    start_under_strategy <- can_start & (natural_start | forced_start)

    current_a[start_under_strategy] <- strategy
    started[start_under_strategy] <- TRUE

    p_y <- expit(-4.35 + 0.035 * tt + beta_treatment * current_a +
                   0.75 * current_l + 0.25 * x1 + 0.35 * x2)
    y <- rbinom(n, 1, p_y) * as.integer(alive)
    alive <- alive & (y == 0)
  }

  mean(!alive)
}

compute_truth <- function(family, n_truth, K, G, beta_treatment, seed = 7001L,
                          grace_regime = "not_applicable") {
  family <- match.arg(family, c("baseline", "grace"))
  if (family == "baseline") {
    r0 <- simulate_truth_baseline(n_truth, K, strategy = 0,
                                  beta_treatment = beta_treatment, seed = seed)
    r1 <- simulate_truth_baseline(n_truth, K, strategy = 1,
                                  beta_treatment = beta_treatment, seed = seed + 1L)
    out_regime <- "not_applicable"
  } else {
    grace_regime <- match.arg(grace_regime, c("stable", "stress"))
    r0 <- simulate_truth_grace(n_truth, K, G, strategy = 0,
                               beta_treatment = beta_treatment, seed = seed,
                               positivity_regime = grace_regime)
    r1 <- simulate_truth_grace(n_truth, K, G, strategy = 1,
                               beta_treatment = beta_treatment, seed = seed + 1L,
                               positivity_regime = grace_regime)
    out_regime <- grace_regime
  }

  data.table::data.table(
    family = family,
    grace_regime = out_regime,
    truth_risk_0 = r0,
    truth_risk_1 = r1,
    truth_survival_0 = 1 - r0,
    truth_survival_1 = 1 - r1,
    truth_rd = r1 - r0,
    truth_rr = r1 / r0,
    truth_log_rr = log(r1 / r0),
    n_truth = n_truth
  )
}
