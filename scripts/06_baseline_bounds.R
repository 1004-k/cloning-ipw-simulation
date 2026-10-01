# Baseline-distinguishable family: treatment-probability clipping in all 1,500
# main-grid cohorts, and three representative cohorts analysed under default,
# no and alternative probability bounds using the same fitted probabilities.
source("R/setup.R")
source("R/revision_analysis.R")
load_logit_solver()

fit_matrix <- function(formula, d, keep = rep(TRUE, nrow(d))) {
  X <- model.matrix(formula, d)
  y <- as.numeric(model.response(model.frame(formula, d)))
  b <- rep(0, ncol(X))
  b[1] <- qlogis(mean(y[keep]))
  f <- ccw_logit(X[keep, , drop = FALSE], y[keep], rep(1, sum(keep)), b)
  stopifnot(f$converged)
  as.numeric(plogis(X %*% f$coefficients))
}

counts <- list()
j <- 0L
for (gamma in c(0, .4, .8)) for (rep in 1:500) {
  seed <- 20260525L + 100000L + 10000L + 1000L * round(gamma * 100) + rep
  set.seed(seed)
  n <- 50000L
  x1 <- rnorm(n); x2 <- rbinom(n, 1, .45); x3 <- rnorm(n)
  l0 <- .6 * x1 + .5 * x2 + rnorm(n)
  a0 <- rbinom(n, 1, plogis(-.15 + .65 * x1 + .55 * x2 + .35 * x3))
  d <- data.table(x1, x2, x3, l0, a0)
  den <- fit_matrix(a0 ~ x1 + x2 + x3 + l0, d)
  num <- mean(a0)
  j <- j + 1L
  counts[[j]] <- data.table(gamma_switch = gamma, replicate = rep, n = n, seed = seed,
                            den_clipped = sum(den < .01 | den > .99),
                            num_clipped = n * as.integer(num < .01 | num > .99),
                            min_den = min(den), max_den = max(den))
  if (rep %% 100 == 0L) cat("Treatment clipping checks", gamma, rep, "\n")
}
fwrite(rbindlist(counts), "results/baseline_treatment_clipping.csv")

ans <- list(); clipping <- list(); j <- 0L
clamp <- function(p, b) pmin(1 - b, pmax(b, p))
for (gamma in c(0, .4, .8)) {
  seed <- 20260525L + 110000L + 1000L * round(gamma * 100) + 1L
  obs <- simulate_baseline_observed(50000, 20, gamma_switch = gamma, seed = seed)
  d <- create_baseline_analysis_data(obs)
  b <- unique(d[, .(id, a0, x1, x2, x3, l0)])
  denA <- fit_matrix(a0 ~ x1 + x2 + x3 + l0, b)
  numA <- mean(b$a0)
  denC <- fit_matrix(censor_formula("rich_aligned", d), d, d$event == 0)
  numC <- fit_matrix(censor_numerator_formula(), d, d$event == 0)
  clipping[[as.character(gamma)]] <- data.table(
    gamma_switch = gamma, n_censor_predictions = nrow(d),
    denC_clipped = sum(denC < .001 | denC > .999),
    numC_clipped = sum(numC < .001 | numC > .999))
  for (mode in c("default", "unbounded", "alternative")) {
    ba <- switch(mode, default = .01, unbounded = 0, alternative = .025)
    bc <- switch(mode, default = .001, unbounded = 0, alternative = .005)
    pd <- clamp(denA, ba)
    pn <- clamp(numA, ba)
    treatment <- ifelse(b$a0 == 1, pn / pd, (1 - pn) / (1 - pd))
    z <- copy(d)
    z[, weight := clamp(1 - numC, bc) / clamp(1 - denC, bc)]
    z[, weight := shift(cumprod(weight), fill = 1), by = id]
    z[, weight := weight * treatment[match(id, b$id)]]
    result <- fast_risk(z)
    result[, `:=`(gamma_switch = gamma, replicate = 1L, seed = seed, mode = mode,
                  treatment_bound = ba, censor_bound = bc)]
    j <- j + 1L
    ans[[j]] <- result
  }
}
fwrite(rbindlist(ans), "results/baseline_bound_sensitivity.csv")
fwrite(rbindlist(clipping), "results/baseline_censor_clipping.csv")
