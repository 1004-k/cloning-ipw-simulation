# Performance summaries from saved replicate-level estimates. No cohort is
# generated, no model is fitted and no resampling is done here.

TARGETS <- c("risk_0", "risk_1", "rd", "log_rr")
SUMMARY_KEYS <- c("family", "grace_regime", "gamma_switch", "implementation",
                  "model_spec", "extension", "G")

reference_key <- function(family, regime, G, extension) {
  paste(family, regime, as.integer(G), extension, sep = "|")
}

normalized_estimates <- function(r) {
  c(risk_0 = r$estimates$normalized_risk_0,
    risk_1 = r$estimates$normalized_risk_1,
    rd = r$estimates$normalized_rd)
}

# Intervention risks used as the targets of every performance measure.
load_references <- function() {
  require_files(c("results/baseline_reference.json", "results/reference_risks.json",
                  "results/extension_reference.json"))
  refs <- list()
  b <- read_json_file("results/baseline_reference.json")
  refs[[reference_key("baseline", "not_applicable", 4, "standard")]] <-
    c(risk_0 = b$estimates$risk_0, risk_1 = b$estimates$risk_1, rd = b$estimates$rd)
  for (r in read_json_file("results/reference_risks.json")) {
    refs[[reference_key("grace", r$regime, 4, "standard")]] <- normalized_estimates(r)
  }
  for (r in read_json_file("results/extension_reference.json")) {
    ext <- if (isTRUE(r$complex_dgm)) "complex" else "standard"
    refs[[reference_key("grace", r$regime, r$G, ext)]] <- normalized_estimates(r)
  }
  # The severe-support extension keeps the stable G = 4 target policy.
  refs[[reference_key("grace", "stable", 4, "severe_support")]] <-
    refs[[reference_key("grace", "stable", 4, "standard")]]
  refs
}

attach_truth <- function(d, refs = load_references()) {
  d <- copy(d)
  key <- reference_key(d$family, d$grace_regime, d$G, d$extension)
  keys <- unique(key)
  missing <- setdiff(keys, names(refs))
  if (length(missing)) stop("No reference risks for: ", paste(missing, collapse = ", "))
  r <- do.call(rbind, refs[keys])[match(key, keys), , drop = FALSE]
  d[, `:=`(truth_risk_0 = r[, "risk_0"], truth_risk_1 = r[, "risk_1"],
           truth_rd = r[, "rd"])]
  d[, truth_log_rr := log(truth_risk_1 / truth_risk_0)]
  d
}

wilson_interval <- function(p, n, z = Z95) {
  center <- (p + z^2 / (2 * n)) / (1 + z^2 / n)
  half <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / (1 + z^2 / n)
  c(center - half, center + half)
}

performance_row <- function(x) {
  B <- nrow(x)
  row <- list(B = B)
  for (target in TARGETS) {
    if (!target %in% names(x)) next
    est <- x[[target]]
    err <- est - x[[paste0("truth_", target)]]
    rmse <- sqrt(mean(err^2, na.rm = TRUE))
    row[[paste0(target, "_mean")]] <- mean(est, na.rm = TRUE)
    row[[paste0(target, "_bias")]] <- mean(err, na.rm = TRUE)
    row[[paste0(target, "_bias_mcse")]] <- sd(err, na.rm = TRUE) / sqrt(B)
    row[[paste0(target, "_sd")]] <- sd(est, na.rm = TRUE)
    row[[paste0(target, "_rmse")]] <- rmse
    row[[paste0(target, "_rmse_mcse")]] <- sd(err^2, na.rm = TRUE) / (2 * rmse * sqrt(B))
    se_col <- paste0("se_", target)
    if (se_col %in% names(x) && !anyNA(x[[se_col]])) {
      se <- x[[se_col]]
      cov <- prop_true(abs(err) <= Z95 * se)
      w <- wilson_interval(cov, B)
      row[[paste0(target, "_mean_se")]] <- mean(se)
      row[[paste0(target, "_se_sd_ratio")]] <- mean(se) / sd(est, na.rm = TRUE)
      row[[paste0(target, "_coverage")]] <- cov
      row[[paste0(target, "_coverage_mcse")]] <- sqrt(cov * (1 - cov) / B)
      row[[paste0(target, "_coverage_mc_low")]] <- w[1]
      row[[paste0(target, "_coverage_mc_high")]] <- w[2]
      row[[paste0(target, "_centered_coverage")]] <-
        prop_true(abs(est - mean(est, na.rm = TRUE)) <= Z95 * se)
    }
  }
  for (col in c("ess", "p99_weight", "max_weight", "n_rows", "n_ids")) {
    if (col %in% names(x)) row[[paste0("median_", col)]] <- median(x[[col]], na.rm = TRUE)
  }
  row
}

summarize_performance <- function(d, keys) {
  groups <- split(d, by = keys, sorted = TRUE, keep.by = TRUE)
  rbindlist(lapply(groups, function(x) {
    c(as.list(x[1, keys, with = FALSE]), performance_row(x))
  }), use.names = TRUE, fill = TRUE)
}

require_complete <- function(ok, what) {
  if (!isTRUE(ok)) {
    stop("The ", what, " is incomplete. Finish the simulations, or use --partial ",
         "for draft summaries.", call. = FALSE)
  }
}

summarize_revision <- function(partial = FALSE) {
  require_files(c("data/original_raw_smmr.csv", "results/core_current_estimates.csv",
                  "results/extensions_current_estimates.csv", "results/bootstrap_current.csv"))
  refs <- load_references()

  original <- fread("data/original_raw_smmr.csv")
  original[, `:=`(bound = .001, extension = "standard")]
  core <- fread("results/core_current_estimates.csv")
  stopifnot(!anyDuplicated(core, by = c("grace_regime", "gamma_switch", "replicate",
                                        "model_spec", "bound")))
  stopifnot(setequal(unique(core$model_spec), c("rich_aligned", "phase_specific", "oracle")))
  core[, `:=`(family = "grace", implementation = "cloned_censoring_ipw",
              extension = "standard")]

  # The rerun pooled rich fits must reproduce the frozen original estimates.
  check <- merge(core[bound == .001 & model_spec == "rich_aligned"],
                 original[family == "grace" & model_spec == "rich_aligned"],
                 by = c("grace_regime", "gamma_switch", "replicate"),
                 suffixes = c("_new", "_old"))
  if (!nrow(check)) stop("No rerun replicate matches the original grid.", call. = FALSE)
  differences <- sapply(c("risk_0", "risk_1", "rd", "se_rd"), function(cn) {
    max(abs(check[[paste0(cn, "_new")]] - check[[paste0(cn, "_old")]]), na.rm = TRUE)
  })
  if (!all(is.finite(differences)) || max(differences) >= 1e-6) {
    stop("Rerun pooled estimates differ from the original grid: ",
         paste(names(differences), signif(differences, 3), collapse = ", "))
  }
  if (!partial) {
    n_cell <- core[bound == .001, .N, by = .(grace_regime, gamma_switch, model_spec)]
    require_complete(all(n_cell$N == 500L) && nrow(core[bound == .001]) == 9000L,
                     "main grid (500 cohorts in each of 18 cells)")
  }

  # Keep the original reduced specifications and baseline comparisons; the
  # original grace pooled rows are replaced by the verified reruns.
  keep <- original[!(family == "grace" & model_spec == "rich_aligned")]
  main <- attach_truth(rbindlist(list(keep, core[bound == .001]), use.names = TRUE,
                                 fill = TRUE), refs)
  fwrite(summarize_performance(main, SUMMARY_KEYS), "results/revision_performance.csv")
  fwrite(main, "results/revision_raw.csv")

  fwrite(summarize_performance(attach_truth(core, refs), c(SUMMARY_KEYS, "bound")),
         "results/bounds_performance.csv")

  # Paired model contrasts within the same generated cohorts.
  default <- core[bound == .001]
  contrasts <- list(c("phase_specific", "rich_aligned"), c("oracle", "rich_aligned"),
                    c("phase_specific", "oracle"))
  paired <- list()
  for (g in split(default, by = c("grace_regime", "gamma_switch"), sorted = TRUE)) {
    for (target in TARGETS) {
      wide <- dcast(g, replicate ~ model_spec, value.var = target)
      for (ab in contrasts) {
        delta <- wide[[ab[1]]] - wide[[ab[2]]]
        se <- sd(delta, na.rm = TRUE) / sqrt(length(delta))
        m <- mean(delta, na.rm = TRUE)
        paired[[length(paired) + 1L]] <- data.table(
          grace_regime = g$grace_regime[1], gamma_switch = g$gamma_switch[1],
          target = target, contrast = paste(ab[1], "minus", ab[2]), B = length(delta),
          mean_difference = m, paired_mcse = se, mc_low = m - Z95 * se, mc_high = m + Z95 * se)
      }
    }
  }
  fwrite(rbindlist(paired), "results/paired_model_comparison.csv")

  extension <- fread("results/extensions_current_estimates.csv")
  stopifnot(!anyDuplicated(extension, by = c("extension", "G", "replicate", "model_spec", "bound")))
  stopifnot(setequal(unique(extension$model_spec),
                     c("rich_aligned", "phase_specific", "oracle", "omit_ltv")))
  extension[, `:=`(family = "grace", grace_regime = "stable", gamma_switch = .8,
                   implementation = "cloned_censoring_ipw")]
  if (!partial) {
    n_cell <- extension[bound == .001, .N, by = .(extension, G, model_spec)]
    require_complete(all(n_cell$N == 200L) && nrow(extension[bound == .001]) == 3200L,
                     "extension grid (200 cohorts in each of 16 cells)")
  }
  fwrite(summarize_performance(attach_truth(extension, refs), c(SUMMARY_KEYS, "bound")),
         "results/extension_performance.csv")

  boot <- fread("results/bootstrap_current.csv")
  stopifnot(!anyDuplicated(boot, by = c("grace_regime", "outer")),
            all(boot$R == 200L), all(boot$n == 5000L))
  if (!partial) {
    n_cell <- boot[, .N, by = grace_regime]
    require_complete(nrow(n_cell) == 2L && all(n_cell$N == 200L),
                     "bootstrap check (200 outer cohorts per regime)")
  }
  boot[, `:=`(family = "grace", G = 4L, extension = "standard")]
  boot <- attach_truth(boot, refs)
  bootrows <- list()
  bootpaired <- list()
  for (x in split(boot, by = "grace_regime", sorted = TRUE)) {
    for (method in c("fixed_weight", "refitted_bootstrap")) {
      y <- copy(x)
      if (method == "refitted_bootstrap") y[, se_rd := bootstrap_se_rd]
      y[, variance_method := method]
      bootrows[[length(bootrows) + 1L]] <- summarize_performance(y, c("grace_regime", "variance_method"))
    }
    error <- x$rd - x$truth_rd
    fixed <- as.numeric(abs(error) <= Z95 * x$se_rd)
    refit <- as.numeric(abs(error) <= Z95 * x$bootstrap_se_rd)
    difference <- refit - fixed
    fits <- x$reference_optimizer_fits
    fits[is.na(fits)] <- 0
    bootpaired[[length(bootpaired) + 1L]] <- data.table(
      grace_regime = x$grace_regime[1], B = nrow(x),
      refitted_minus_fixed_coverage = mean(difference),
      paired_mcse = sd(difference) / sqrt(nrow(x)),
      mean_refitted_minus_fixed_se = mean(x$bootstrap_se_rd - x$se_rd),
      reference_optimizer_fits = as.integer(sum(fits)),
      cohorts_using_reference_optimizer = as.integer(sum(fits > 0)))
  }
  fwrite(rbindlist(bootrows, fill = TRUE), "results/bootstrap_performance.csv")
  fwrite(rbindlist(bootpaired), "results/bootstrap_paired_comparison.csv")

  # Agreement of the independent implementation (scripts/validate_reference.R)
  # with the main reference risks, within combined Monte Carlo error.
  independent_path <- c("results/independent_reference.csv",
                        "results/independent_reference_R.csv")
  independent_path <- independent_path[file.exists(independent_path)][1]
  if (is.na(independent_path)) stop("Run scripts/validate_reference.R first.")
  independent <- fread(independent_path)
  truthfiles <- c(read_json_file("results/reference_risks.json"),
                  read_json_file("results/extension_reference.json"))
  audit <- lapply(seq_len(nrow(independent)), function(i) {
    z <- independent[i]
    complex <- isTRUE(as.logical(z$complex))
    ref <- refs[[reference_key("grace", z$regime, z$G,
                               if (complex) "complex" else "standard")]][[z$estimand]]
    tf <- Find(function(tt) tt$regime == z$regime && tt$G == z$G &&
                 isTRUE(tt$complex_dgm) == complex, truthfiles)
    ref_se <- tf$mcse[[paste0("normalized_", z$estimand)]]
    list(regime = z$regime, G = as.integer(z$G), complex = complex, estimand = z$estimand,
         difference = z$estimate - ref,
         combined_mc_z = (z$estimate - ref) / sqrt(z$mcse^2 + ref_se^2))
  })
  max_z <- max(abs(vapply(audit, `[[`, numeric(1), "combined_mc_z")))
  if (max_z >= 5) stop("Independent reference check failed (|z| = ", round(max_z, 2), ")")

  write_json_file(list(partial = partial,
                       pooled_max_absolute_differences = as.list(differences),
                       independent_truth_checks = audit,
                       core_datasets = nrow(core) %/% 9L,
                       extension_datasets = nrow(extension) %/% 12L,
                       bootstrap_outer_datasets = nrow(boot)),
                  "results/validation_summary.json")
  cat("Summaries saved; partial =", partial, "; core datasets =", nrow(core) %/% 9L, "\n")
  invisible(TRUE)
}

# Strategy-specific risk performance (Table S4C) and the reference bridge
# (Table S6B), computed from the saved estimates.
publication_summaries <- function() {
  require_files(c("results/core_current_estimates.csv", "results/revision_performance.csv",
                  "data/original_truth_smmr.csv"))
  raw <- fread("results/core_current_estimates.csv")
  default <- raw[bound == .001]
  refs_json <- read_json_file("results/reference_risks.json")
  refs <- setNames(lapply(refs_json, `[[`, "estimates"),
                   vapply(refs_json, `[[`, character(1), "regime"))
  old <- fread("data/original_truth_smmr.csv")

  bridge <- list()
  pooled <- default[model_spec == "rich_aligned" & gamma_switch == .8]
  for (x in split(pooled, by = "grace_regime", sorted = TRUE)) {
    reg <- x$grace_regime[1]
    definitions <- list(
      list("Natural initiation; independent event draws; N=1,000,000",
           old[grace_regime == reg, truth_rd][1]),
      list("Natural initiation; integrated events; N=5,000,000",
           refs[[reg]]$natural_risk_1 - refs[[reg]]$natural_risk_0),
      list("Normalized compatible actions; integrated events; N=5,000,000",
           refs[[reg]]$normalized_rd))
    for (def in definitions) {
      target <- def[[2]]
      covered <- abs(x$rd - target) <= Z95 * x$se_rd
      covered[is.na(covered)] <- FALSE
      bridge[[length(bridge) + 1L]] <- data.table(
        regime = reg, reference = def[[1]], reference_rd = target,
        rd_bias = mean(x$rd - target, na.rm = TRUE), coverage = mean(covered),
        covered = sum(covered), B = nrow(x))
    }
  }
  bridge <- rbindlist(bridge)
  fwrite(bridge, "results/publication_reference_bridge.csv")

  perf <- fread("results/revision_performance.csv")
  arm <- list()
  for (x in split(default, by = c("grace_regime", "gamma_switch", "model_spec"), sorted = TRUE)) {
    reg <- x$grace_regime[1]; gamma <- x$gamma_switch[1]; model <- x$model_spec[1]
    s <- perf[which(perf$family == "grace" & perf$grace_regime == reg &
                      perf$gamma_switch == gamma & perf$model_spec == model)[1]]
    for (g in 0:1) {
      key <- paste0("risk_", g)
      est <- x[[key]]
      se <- x[[paste0("se_", key)]]
      err <- est - refs[[reg]][[paste0("normalized_", key)]]
      sd_est <- sd(est, na.rm = TRUE)
      cov <- prop_true(abs(err) <= Z95 * se)
      # Must agree with the general performance summary of the same replicates.
      stopifnot(abs(mean(err, na.rm = TRUE) - s[[paste0(key, "_bias")]]) < 1e-12,
                abs(cov - s[[paste0(key, "_coverage")]]) < 1e-12)
      arm[[length(arm) + 1L]] <- data.table(
        regime = reg, gamma = gamma, model = model, strategy = g, B = nrow(x),
        bias = mean(err, na.rm = TRUE), bias_mcse = sd_est / sqrt(nrow(x)), coverage = cov,
        coverage_mc_low = s[[paste0(key, "_coverage_mc_low")]],
        coverage_mc_high = s[[paste0(key, "_coverage_mc_high")]],
        mean_se_sd = mean(se) / sd_est,
        centered_coverage = prop_true(abs(est - mean(est, na.rm = TRUE)) <= Z95 * se))
    }
  }
  arm <- rbindlist(arm)
  stopifnot(nrow(arm) == 36L, nrow(bridge) == 6L)
  fwrite(arm, "results/publication_strategy_risks.csv")
  cat("Saved strategy-specific risk summaries (36 rows) and the reference bridge (6 rows).\n")
  invisible(TRUE)
}
