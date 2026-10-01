# Intervention-risk references (Supplementary Methods A).
#
# Covariate and initiation histories are simulated in full, but event draws are
# integrated analytically: each trajectory contributes its conditional risk
# 1 - prod_t {1 - h(t)}. Within a trajectory, the same random numbers are shared
# by both strategies and, for grace-period strategies, by both initiation
# policies, which gives precise paired contrasts. Monte Carlo standard errors are
# the standard deviation of the trajectory-level values divided by sqrt(n).

with_reference_rng <- function(seed, code) {
  old_kind <- RNGkind()
  on.exit(RNGkind(old_kind[1], old_kind[2], old_kind[3]), add = TRUE)
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  set.seed(seed)
  force(code)
}

moment_summary <- function(total, cross, count, names) {
  mean <- total / count
  cov <- (cross - tcrossprod(total) / count) / (count - 1)
  list(estimates = as.list(setNames(mean, names)),
       mcse = as.list(setNames(sqrt(diag(cov) / count), names)),
       covariance_of_mean = cov / count)
}

# Baseline-distinguishable family: both strategies start at time zero and are
# sustained; the event in interval t uses treatment from the preceding interval.
baseline_reference <- function(n = 5e6, chunk = 1e5, seed = 2026092302L, K = 20L) {
  with_reference_rng(seed, {
    total <- numeric(3)
    cross <- matrix(0, 3, 3)
    count <- 0
    for (offset in seq(0, n - 1, by = chunk)) {
      m <- as.integer(min(chunk, n - offset))
      x1 <- rnorm(m)
      x2 <- rbinom(m, 1, .45)
      x3 <- rnorm(m)  # drawn to keep the generating order; not used by the intervention
      l0 <- .6 * x1 + .5 * x2 + rnorm(m)
      L <- cbind(l0, l0)
      a <- matrix(rep(c(0, 1), each = m), m, 2)
      surv <- matrix(1, m, 2)
      for (t in seq_len(K)) {
        L <- .65 * L + .30 * a + .25 * x1 + .20 * x2 + rnorm(m, 0, .8)
        h <- plogis(-4.25 + .035 * t + log(.8) * a + .75 * L + .25 * x1 + .35 * x2)
        surv <- surv * (1 - h)
      }
      r <- 1 - surv
      v <- cbind(r, r[, 2] - r[, 1])
      total <- total + colSums(v)
      cross <- cross + crossprod(v)
      count <- count + m
    }
    s <- moment_summary(total, cross, count, c("risk_0", "risk_1", "rd"))
    list(regime = "baseline", n = count, seed = seed, K = K,
         estimates = s$estimates, mcse = s$mcse)
  })
}

# Grace-period family. Columns 1-2: strategies 0 and 1 under the normalized
# compatible-action policy; columns 3-4: the same strategies when initiation
# occurs with the observed probability p(t). Initiation is forced at an active
# trigger or the deadline, and treatment is then sustained.
grace_reference <- function(regime = c("stable", "stress"), n = 5e6, chunk = 1e5,
                            seed = 2026092301L, G = 4L, K = 20L, complex_dgm = FALSE) {
  regime <- match.arg(regime)
  if (complex_dgm && regime != "stable") stop("The complex mechanism uses the stable regime")
  with_reference_rng(seed, {
    total <- numeric(6)
    cross <- matrix(0, 6, 6)
    count <- 0
    for (offset in seq(0, n - 1, by = chunk)) {
      m <- as.integer(min(chunk, n - offset))
      x1 <- rnorm(m)
      x2 <- rbinom(m, 1, .45)
      x3 <- rnorm(m)
      l0 <- .6 * x1 + .5 * x2 + rnorm(m)
      g <- matrix(rep(c(0, 1, 0, 1), each = m), m, 4)
      L <- matrix(l0, m, 4)
      a <- matrix(0, m, 4)
      started <- matrix(FALSE, m, 4)
      surv <- matrix(1, m, 4)
      for (t in seq_len(K)) {
        eps <- rnorm(m, 0, .8)
        extra <- if (complex_dgm) .10 * sin(L) + .15 * x1 * x2 else 0
        L <- .65 * L + .25 * a + .25 * x1 + .20 * x2 + extra + eps
        if (t <= G) {
          u <- runif(m)
          if (regime == "stable") {
            if (complex_dgm) {
              p <- plogis(-1.35 + .45 * L + .15 * x3 + .08 * t + .20 * sin(L) + .20 * x1 * x2)
              q <- plogis(-.05 + .75 * x1 + .40 * x2 + .35 * L + .25 * x1 * L)
            } else {
              p <- plogis(-1.35 + .45 * L + .15 * x3 + .08 * t)
              q <- plogis(-.05 + .30 * x1 + .15 * x2 + .15 * L)
            }
            threshold <- .50
          } else {
            p <- plogis(-2.10 + .65 * L + .20 * x3 + .10 * t)
            q <- plogis(-.10 + .50 * x1 + .25 * x2 + .25 * L)
            threshold <- .25
          }
          qg <- ifelse(g == 1, q, 1 - q)
          prob <- p
          prob[, 1:2] <- (p * qg / (1 - p + p * qg))[, 1:2]
          now <- !started & ((u < prob) | (L > threshold) | (t == G))
          started <- started | now
          a <- ifelse(started, g, 0)
        }
        extra <- if (complex_dgm) .20 * x1 * a + .15 * L^2 / (1 + abs(L)) else 0
        h <- plogis(-4.35 + .035 * t + log(.80) * a + .75 * L + .25 * x1 + .35 * x2 + extra)
        surv <- surv * (1 - h)
      }
      risks <- 1 - surv
      rd <- risks[, 2] - risks[, 1]
      delta <- rd - (risks[, 4] - risks[, 3])
      vals <- cbind(risks, rd, delta)
      total <- total + colSums(vals)
      cross <- cross + crossprod(vals)
      count <- count + m
    }
    names <- c("normalized_risk_0", "normalized_risk_1", "natural_risk_0",
               "natural_risk_1", "normalized_rd", "rd_policy_difference")
    s <- moment_summary(total, cross, count, names)
    list(regime = regime, n = count, seed = seed, G = G, K = K, complex_dgm = complex_dgm,
         estimates = s$estimates, mcse = s$mcse,
         covariance_of_mean = s$covariance_of_mean)
  })
}

# Performance of the frozen original-grid estimates against the references used
# in the original analysis (audit table).
original_grid_performance <- function(path = "data/original_raw_smmr.csv",
                                      out = "results/existing_performance.csv") {
  d <- fread(path)
  keys <- c("family", "grace_regime", "gamma_switch", "implementation", "model_spec")
  rows <- d[, {
    row <- list(B = .N)
    for (target in c("risk_0", "risk_1", "rd", "log_rr")) {
      est <- get(target)
      e <- est - get(paste0("truth_", target))
      rmse <- sqrt(mean(e^2, na.rm = TRUE))
      row[[paste0(target, "_bias")]] <- mean(e, na.rm = TRUE)
      row[[paste0(target, "_bias_mcse")]] <- sd(e, na.rm = TRUE) / sqrt(.N)
      row[[paste0(target, "_rmse")]] <- rmse
      row[[paste0(target, "_rmse_mcse")]] <- sd(e^2, na.rm = TRUE) / (2 * rmse * sqrt(.N))
      row[[paste0(target, "_empirical_sd")]] <- sd(est, na.rm = TRUE)
      se_col <- paste0("se_", target)
      if (se_col %in% names(.SD)) {
        se <- get(se_col)
        cov <- prop_true(abs(e) <= Z95 * se)
        row[[paste0(target, "_coverage")]] <- cov
        row[[paste0(target, "_coverage_mcse")]] <- sqrt(cov * (1 - cov) / .N)
        row[[paste0(target, "_centered_coverage")]] <-
          prop_true(abs(est - mean(est, na.rm = TRUE)) <= Z95 * se)
        row[[paste0(target, "_mean_se")]] <- mean(se, na.rm = TRUE)
        row[[paste0(target, "_se_sd_ratio")]] <- mean(se, na.rm = TRUE) / sd(est, na.rm = TRUE)
      }
    }
    row
  }, keyby = keys, .SDcols = names(d)]
  fwrite(rows, out)
  invisible(rows)
}
