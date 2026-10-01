# Check that the vectorized clone construction reproduces the frozen
# original function exactly, for the main regimes and every extension.
source("R/setup.R")
source("R/revision_analysis.R")
source("R/extensions.R")

checks <- list()
for (regime in c("stable", "stress")) {
  obs <- simulate_grace_observed(50000L, 20L, 4L, gamma_switch = .8, seed = 20260601L,
                                 positivity_regime = regime)
  t1 <- system.time(a <- create_grace_clones_reference(obs, 4L))[["elapsed"]]
  t2 <- system.time(b <- create_grace_clones(obs, 4L))[["elapsed"]]
  stopifnot(identical(a, b))
  checks[[regime]] <- data.table(scenario = regime, n = 50000L, rows = nrow(a),
                                 exactly_identical = TRUE, original_elapsed = t1,
                                 vectorized_elapsed = t2)
}
for (scenario in c("standard", "severe_support", "complex")) for (G in c(2L, 6L)) {
  obs <- simulate_extension(1000L, G = G, scenario = scenario, seed = 20260602L)
  a <- create_grace_clones_reference(obs, G)
  b <- create_grace_clones(obs, G)
  stopifnot(identical(a, b))
  checks[[paste(scenario, G)]] <- data.table(scenario = paste(scenario, G), n = 1000L,
                                             rows = nrow(a), exactly_identical = TRUE,
                                             original_elapsed = NA_real_,
                                             vectorized_elapsed = NA_real_)
}
fwrite(rbindlist(checks), "results/compatibility_equivalence.csv")
print(rbindlist(checks))
