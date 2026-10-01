# Second, independent implementation of the intervention algorithm in
# Supplementary Methods A. It simulates each grace-period scenario directly,
# without chunking or a shared second policy. scripts/08_summarize.R compares it
# with the main reference files in results/ (difference within five combined
# Monte Carlo standard errors).
source("R/setup.R")

reference_check <- function(regime = "stable", G = 4L, complex = FALSE,
                            n = 500000L, seed = 91823L) {
  old_kind <- RNGkind()
  on.exit(RNGkind(old_kind[1], old_kind[2], old_kind[3]), add = TRUE)
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  set.seed(seed)
  x1 <- rnorm(n); x2 <- rbinom(n, 1, .45); x3 <- rnorm(n)
  l0 <- .6 * x1 + .5 * x2 + rnorm(n)
  L <- cbind(l0, l0)
  a <- matrix(0, n, 2)
  started <- matrix(FALSE, n, 2)
  S <- matrix(1, n, 2)
  g <- matrix(rep(0:1, each = n), n, 2)
  for (t in 1:20) {
    extra <- if (complex) .10 * sin(L) + .15 * x1 * x2 else 0
    L <- .65 * L + .25 * a + .25 * x1 + .20 * x2 + extra + rnorm(n, 0, .8)
    if (t <= G) {
      u <- runif(n)
      if (regime == "stable") {
        p <- plogis(-1.35 + .45 * L + .15 * x3 + .08 * t)
        q <- plogis(-.05 + .30 * x1 + .15 * x2 + .15 * L)
        threshold <- .5
        if (complex) {
          p <- plogis(-1.35 + .45 * L + .15 * x3 + .08 * t + .20 * sin(L) + .20 * x1 * x2)
          q <- plogis(-.05 + .75 * x1 + .40 * x2 + .35 * L + .25 * x1 * L)
        }
      } else {
        p <- plogis(-2.10 + .65 * L + .20 * x3 + .10 * t)
        q <- plogis(-.10 + .50 * x1 + .25 * x2 + .25 * L)
        threshold <- .25
      }
      qg <- ifelse(g == 1, q, 1 - q)
      prob <- p * qg / (1 - p + p * qg)
      started <- started | (u < prob) | (L > threshold) | (t == G)
      a <- ifelse(started, g, 0)
    }
    extra <- if (complex) .20 * x1 * a + .15 * L^2 / (1 + abs(L)) else 0
    hazard <- plogis(-4.35 + .035 * t + log(.8) * a + .75 * L + .25 * x1 + .35 * x2 + extra)
    S <- S * (1 - hazard)
  }
  v <- cbind(1 - S, (1 - S[, 2]) - (1 - S[, 1]))
  data.table(regime = regime, G = G, complex = complex, n = n, seed = seed,
             estimand = c("risk_0", "risk_1", "rd"),
             estimate = colMeans(v), mcse = apply(v, 2, sd) / sqrt(n))
}

scenarios <- data.table(regime = c("stable", "stress", "stable", "stable", "stable"),
                        G = c(4L, 4L, 2L, 6L, 4L),
                        complex = c(FALSE, FALSE, FALSE, FALSE, TRUE))
out <- rbindlist(lapply(seq_len(nrow(scenarios)), function(i) {
  z <- scenarios[i]
  reference_check(z$regime, z$G, z$complex)
}))
fwrite(out, "results/independent_reference.csv")
print(out)
