# Independent arithmetic checks of the saved summaries. Every performance
# measure in results/revision_performance.csv is recomputed from the
# replicate-level file results/revision_raw.csv, Wilson Monte Carlo intervals
# are recomputed from coverage and B, and the strategy-specific summaries are
# compared with the general summaries. Nothing is simulated or fitted.
# Usage: Rscript scripts/check_summaries.R
source("R/setup.R")
source("R/summaries.R")

require_files(c("results/revision_raw.csv", "results/revision_performance.csv"))
raw <- fread("results/revision_raw.csv")
perf <- fread("results/revision_performance.csv")

key_of <- function(d) do.call(paste, c(lapply(SUMMARY_KEYS, function(k) d[[k]]), sep = "|"))
groups <- split(seq_len(nrow(raw)), key_of(raw))
perf_keys <- key_of(perf)

max_error <- 0
metric_checks <- 0L
for (i in seq_len(nrow(perf))) {
  s <- perf[i]
  x <- raw[groups[[perf_keys[i]]]]
  if (nrow(x) != s$B) stop("Replicate count mismatch for ", perf_keys[i])
  for (target in TARGETS) {
    est <- x[[target]]
    e <- est - x[[paste0("truth_", target)]]
    rmse <- sqrt(mean(e^2, na.rm = TRUE))
    computed <- list(
      bias = mean(e, na.rm = TRUE),
      bias_mcse = sd(e, na.rm = TRUE) / sqrt(nrow(x)),
      rmse = rmse,
      rmse_mcse = sd(e^2, na.rm = TRUE) / (2 * rmse * sqrt(nrow(x))))
    se <- x[[paste0("se_", target)]]
    if (!is.null(se) && !anyNA(se)) {
      computed$coverage <- prop_true(abs(e) <= Z95 * se)
      computed$se_sd_ratio <- mean(se) / sd(est, na.rm = TRUE)
      computed$centered_coverage <- prop_true(abs(est - mean(est, na.rm = TRUE)) <= Z95 * se)
    }
    for (metric in names(computed)) {
      stored <- s[[paste0(target, "_", metric)]]
      difference <- abs(computed[[metric]] - stored)
      if (!is.finite(difference) || difference >= 1e-10) {
        stop("Summary mismatch: ", perf_keys[i], " ", target, "_", metric)
      }
      max_error <- max(max_error, difference)
      metric_checks <- metric_checks + 1L
    }
  }
}

wilson_checks <- 0L
for (path in c("results/revision_performance.csv", "results/extension_performance.csv",
               "results/bounds_performance.csv", "results/bootstrap_performance.csv")) {
  if (!file.exists(path)) next
  d <- fread(path)
  for (target in TARGETS) {
    cov <- paste0(target, "_coverage")
    if (!cov %in% names(d)) next
    for (j in which(!is.na(d[[cov]]))) {
      w <- wilson_interval(d[[cov]][j], d$B[j])
      if (max(abs(w - c(d[[paste0(cov, "_mc_low")]][j], d[[paste0(cov, "_mc_high")]][j]))) >= 1e-12) {
        stop("Wilson interval mismatch in ", path, " row ", j)
      }
      wilson_checks <- wilson_checks + 1L
    }
  }
}

arm_checks <- 0L
if (file.exists("results/publication_strategy_risks.csv")) {
  arm <- fread("results/publication_strategy_risks.csv")
  for (j in seq_len(nrow(arm))) {
    a <- arm[j]
    s <- perf[family == "grace" & grace_regime == a$regime & abs(gamma_switch - a$gamma) < 1e-9 &
                model_spec == a$model]
    key <- paste0("risk_", a$strategy)
    if (nrow(s) != 1L ||
        abs(a$bias - s[[paste0(key, "_bias")]]) >= 1e-12 ||
        abs(a$coverage - s[[paste0(key, "_coverage")]]) >= 1e-12 ||
        abs(a$centered_coverage - s[[paste0(key, "_centered_coverage")]]) >= 1e-12) {
      stop("Strategy-specific summary mismatch in row ", j)
    }
    arm_checks <- arm_checks + 1L
  }
}

report <- list(status = "passed",
               scope = "Arithmetic checks of saved summaries; no simulation or model fitting.",
               performance_rows = nrow(perf), replicate_rows = nrow(raw),
               metric_checks = metric_checks, maximum_absolute_difference = max_error,
               wilson_intervals_checked = wilson_checks, strategy_rows_checked = arm_checks)
write_json_file(report, "results/summary_checks.json")
cat(jsonlite::toJSON(report, auto_unbox = TRUE, pretty = TRUE), "\n")
