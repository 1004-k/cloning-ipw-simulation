# Formatted versions of the main and supplementary tables, built only from the
# saved summaries in results/. Each builder returns a data.table whose column
# names are the printed headers.

MODEL_LABELS <- c(rich_aligned = "Pooled rich", phase_specific = "Phase-specific",
                  oracle = "Oracle", baseline_only = "Baseline-only",
                  omit_ltv = "Omit continuous L(t)", minimal = "Minimal")
CORE_MODELS <- c("rich_aligned", "phase_specific", "oracle")
GAMMAS <- c(0, .4, .8)
GAMMA <- "\u03b3"
DELTA <- "\u0394"
EN_DASH <- "\u2013"
EM_DASH <- "\u2014"

# Fixed decimals without a negative zero ("-0.0000" is printed as "0.0000").
num <- function(x, digits = 4) {
  out <- sprintf(paste0("%.", digits, "f"), x)
  neg_zero <- !is.na(x) & startsWith(out, "-") & suppressWarnings(as.numeric(out)) == 0
  out[neg_zero] <- substring(out[neg_zero], 2)
  out
}
f3 <- function(x) sprintf("%.3f", x)
comma <- function(x, digits = 0) formatC(as.numeric(x), format = "f", digits = digits, big.mark = ",")
capitalize <- function(x) paste0(toupper(substring(x, 1, 1)), substring(x, 2))
model_label <- function(x) unname(MODEL_LABELS[x])
estimate_mc <- function(x, key, digits = 4) {
  paste0(num(x[[key]], digits), " (", num(x[[paste0(key, "_mcse")]], digits), ")")
}
coverage_ci <- function(x, target = "rd") {
  sprintf("%.3f (%.3f%s%.3f)", x[[paste0(target, "_coverage")]],
          x[[paste0(target, "_coverage_mc_low")]], EN_DASH,
          x[[paste0(target, "_coverage_mc_high")]])
}
family_regime <- function(family, regime) {
  ifelse(family == "baseline", "Baseline", capitalize(regime))
}

# One performance row (implementation-level duplicates of the baseline
# family are excluded, as in the paper).
perf_row <- function(perf, regime, gamma, spec, family = "grace") {
  # The selection is computed outside `[` so that arguments are never
  # confused with columns of the same name.
  keep <- perf$family == family & perf$grace_regime == regime &
    abs(perf$gamma_switch - gamma) < 1e-9 & perf$model_spec == spec &
    perf$implementation != "cloned_redundant_ipw"
  if (!any(keep)) stop("No summary for ", family, "/", regime, "/", gamma, "/", spec)
  perf[which(keep)[1]]
}

with_headers <- function(rows, headers) {
  out <- rbindlist(lapply(rows, as.list))
  setnames(out, headers)
  out
}

table_2 <- function(perf) {
  rows <- list()
  for (regime in c("stable", "stress")) for (gamma in GAMMAS) for (spec in CORE_MODELS) {
    x <- perf_row(perf, regime, gamma, spec)
    rows[[length(rows) + 1L]] <- c(
      capitalize(regime), sprintf("%.1f", gamma), model_label(spec),
      estimate_mc(x, "risk_0_bias"), estimate_mc(x, "risk_1_bias"), estimate_mc(x, "rd_bias"),
      f3(x$risk_0_coverage), f3(x$risk_1_coverage), f3(x$rd_coverage))
  }
  with_headers(rows, c("Regime", GAMMA, "Model", "Risk 0 bias (MCSE)", "Risk 1 bias (MCSE)",
                       "RD bias (MCSE)", "Risk 0 coverage", "Risk 1 coverage", "RD coverage"))
}

table_3 <- function(perf) {
  cells <- list(list("baseline", "not_applicable", "rich_aligned"),
                list("grace", "stable", CORE_MODELS),
                list("grace", "stress", CORE_MODELS))
  rows <- list()
  for (cell in cells) for (gamma in GAMMAS) for (spec in cell[[3]]) {
    x <- perf_row(perf, cell[[2]], gamma, spec, cell[[1]])
    rows[[length(rows) + 1L]] <- c(
      family_regime(cell[[1]], cell[[2]]), sprintf("%.1f", gamma), model_label(spec),
      estimate_mc(x, "rd_rmse"), coverage_ci(x), f3(x$rd_se_sd_ratio),
      f3(x$rd_centered_coverage))
  }
  with_headers(rows, c("Family / regime", GAMMA, "Model", "RMSE (MCSE)",
                       "Coverage (95% MC interval)", "Mean SE / empirical SD",
                       "Centered coverage"))
}

# Direct versus redundant-clone baseline analyses: largest absolute differences.
table_s3 <- function(original) {
  b <- original[family == "baseline"]
  cols <- c("gamma_switch", "model_spec", "replicate", "rd", "log_rr", "ess")
  m <- merge(b[implementation == "direct_joint_ipw", ..cols],
             b[implementation == "cloned_redundant_ipw", ..cols],
             by = c("gamma_switch", "model_spec", "replicate"),
             suffixes = c("_direct", "_cloned"))
  rows <- lapply(GAMMAS, function(gm) {
    x <- m[which(abs(m$gamma_switch - gm) < 1e-9)]
    c(sprintf("%.1f", gm), vapply(c("rd", "log_rr", "ess"), function(v) {
      sprintf("%.3g", max(abs(x[[paste0(v, "_direct")]] - x[[paste0(v, "_cloned")]]), na.rm = TRUE))
    }, character(1)))
  })
  with_headers(rows, c(GAMMA, paste0("Maximum |", DELTA, "RD|"),
                       paste0("Maximum |", DELTA, "log RR|"),
                       paste0("Maximum |", DELTA, "row ESS|")))
}

full_grid <- function(perf) {
  z <- perf[implementation != "cloned_redundant_ipw"]
  setorderv(z, c("family", "grace_regime", "gamma_switch", "model_spec"))
  z
}

table_s4 <- function(perf, target = c("rd", "log_rr")) {
  target <- match.arg(target)
  z <- full_grid(perf)
  rows <- lapply(seq_len(nrow(z)), function(i) {
    x <- z[i]
    c(family_regime(x$family, x$grace_regime), sprintf("%.1f", x$gamma_switch),
      model_label(x$model_spec), as.character(as.integer(x$B)),
      estimate_mc(x, paste0(target, "_bias")), estimate_mc(x, paste0(target, "_rmse")),
      coverage_ci(x, target), f3(x[[paste0(target, "_se_sd_ratio")]]))
  })
  with_headers(rows, c("Family / regime", GAMMA, "Model", "B", "Bias (MCSE)", "RMSE (MCSE)",
                       "Coverage (95% MC interval)", "Mean SE / SD"))
}

table_s4c <- function(arm) {
  rows <- list()
  for (reg in c("stable", "stress")) for (gm in GAMMAS) for (spec in CORE_MODELS) for (g in 0:1) {
    keep <- arm$regime == reg & abs(arm$gamma - gm) < 1e-9 & arm$model == spec & arm$strategy == g
    if (!any(keep)) stop("Missing strategy-specific summary: ", reg, "/", gm, "/", spec, "/", g)
    x <- arm[which(keep)[1]]
    rows[[length(rows) + 1L]] <- c(
      capitalize(reg), sprintf("%.1f", gm), model_label(spec), as.character(g),
      paste0(num(x$bias), " (", num(x$bias_mcse), ")"),
      sprintf("%.3f (%.3f%s%.3f)", x$coverage, x$coverage_mc_low, EN_DASH, x$coverage_mc_high),
      f3(x$mean_se_sd), f3(x$centered_coverage))
  }
  with_headers(rows, c("Regime", GAMMA, "Model", "Strategy g", "Bias (MCSE)",
                       "Coverage (95% MC interval)", "Mean SE / SD", "Centered coverage"))
}

table_s5a <- function(perf) {
  z <- full_grid(perf)
  rows <- lapply(seq_len(nrow(z)), function(i) {
    x <- z[i]
    c(family_regime(x$family, x$grace_regime), sprintf("%.1f", x$gamma_switch),
      model_label(x$model_spec), comma(x$median_ess), sprintf("%.2f", x$median_p99_weight),
      sprintf("%.2f", x$median_max_weight), comma(x$median_n_rows), comma(x$median_n_ids))
  })
  with_headers(rows, c("Family / regime", GAMMA, "Model", "Row ESS", "99th percentile",
                       "Maximum weight", "Analysis rows", "Contributing people"))
}

table_s5b <- function(risksets) {
  r <- risksets[abs(gamma_switch - .8) < 1e-9 & t %in% c(1, 4, 10, 20)]
  agg <- r[, lapply(.SD, median, na.rm = TRUE),
           by = .(grace_regime, model_spec, analysis_strategy, t),
           .SDcols = c("n_risk", "ess", "relative_ess")]
  setorderv(agg, c("grace_regime", "model_spec", "analysis_strategy", "t"))
  rows <- lapply(seq_len(nrow(agg)), function(i) {
    x <- agg[i]
    c(capitalize(x$grace_regime), model_label(x$model_spec),
      as.character(as.integer(x$analysis_strategy)), as.character(as.integer(x$t)),
      comma(x$n_risk), comma(x$ess), f3(x$relative_ess))
  })
  with_headers(rows, c("Regime", "Model", "g", "Interval", "People at risk", "ESS",
                       "Relative ESS"))
}

# Reference risks: the 5,000,000-trajectory references and the
# 1,000,000-trajectory references of the original analysis.
table_s6a <- function(base_ref, refs, extension_refs, original_truth) {
  est_se <- function(est, se) sprintf("%.6f (%.6f)", est, se)
  b <- base_ref
  rows <- list(c("Baseline", paste0("Sustain from time zero; N=", comma(b$n)),
                 est_se(b$estimates$risk_0, b$mcse$risk_0),
                 est_se(b$estimates$risk_1, b$mcse$risk_1),
                 sprintf("%.6f", b$estimates$rd), sprintf("%.7f", b$mcse$rd), EM_DASH))
  for (i in seq_len(nrow(original_truth))) {
    rr <- original_truth[i]
    n <- as.numeric(rr$n_truth)
    r0 <- if ("risk_0" %in% names(rr)) rr$risk_0 else rr$truth_risk_0
    r1 <- if ("risk_1" %in% names(rr)) rr$risk_1 else rr$truth_risk_1
    se0 <- sqrt(r0 * (1 - r0) / n)
    se1 <- sqrt(r1 * (1 - r1) / n)
    baseline <- rr$family == "baseline"
    rows[[length(rows) + 1L]] <- c(
      if (baseline) "Baseline" else capitalize(rr$grace_regime),
      paste0(if (baseline) "Sustain from time zero" else "Natural initiation p(t)",
             "; independent events; N=", comma(n)),
      est_se(r0, se0), est_se(r1, se1), sprintf("%.6f", r1 - r0),
      sprintf("%.7f", sqrt(se0^2 + se1^2)), EM_DASH)
  }
  for (rr in c(refs, extension_refs)) {
    complex <- isTRUE(rr$complex_dgm)
    name <- paste0(capitalize(rr$regime), ", G=", rr$G, if (complex) " complex" else "")
    e <- rr$estimates
    m <- rr$mcse
    rows[[length(rows) + 1L]] <- c(
      name, paste0("Normalized compatible actions; N=", comma(rr$n)),
      est_se(e$normalized_risk_0, m$normalized_risk_0),
      est_se(e$normalized_risk_1, m$normalized_risk_1),
      sprintf("%.6f", e$normalized_rd), sprintf("%.7f", m$normalized_rd),
      sprintf("%.6f (%.7f)", e$rd_policy_difference, m$rd_policy_difference))
    if (rr$G == 4 && !complex) {
      # Natural-policy RD and its MCSE from the covariance of the trajectory means.
      cv <- do.call(rbind, lapply(rr$covariance_of_mean, unlist))
      rd_se <- sqrt(cv[4, 4] + cv[3, 3] - 2 * cv[3, 4])
      rows[[length(rows) + 1L]] <- c(
        name, paste0("Natural initiation p(t); integrated events; N=", comma(rr$n)),
        est_se(e$natural_risk_0, m$natural_risk_0),
        est_se(e$natural_risk_1, m$natural_risk_1),
        sprintf("%.6f", e$natural_risk_1 - e$natural_risk_0), sprintf("%.7f", rd_se), EM_DASH)
    }
  }
  with_headers(rows, c("Scenario", "Policy / draws", "Risk 0 (MCSE)", "Risk 1 (MCSE)", "RD",
                       "RD MCSE", paste0("Paired ", DELTA, "RD (MCSE)")))
}

table_s6b <- function(bridge) {
  rows <- lapply(seq_len(nrow(bridge)), function(i) {
    x <- bridge[i]
    c(capitalize(x$regime), x$reference, sprintf("%.6f", x$reference_rd),
      sprintf("%.6f", x$rd_bias), f3(x$coverage), paste0(x$covered, "/", x$B))
  })
  with_headers(rows, c("Regime", "Reference policy and precision", "Reference RD", "RD bias",
                       "RD coverage", "Covered / B"))
}

# Paired bounding sensitivity: the same fitted probabilities with default,
# no and alternative censoring-probability bounds.
table_s7a <- function(clipping, estimates) {
  ca <- clipping[, .(n = sum(as.numeric(n)), den_clipped = sum(as.numeric(den_clipped))),
                 by = .(grace_regime, gamma_switch, model_spec)]
  setorderv(ca, c("grace_regime", "gamma_switch", "model_spec"))
  rows <- lapply(seq_len(nrow(ca)), function(i) {
    x <- ca[i]
    z <- estimates[which(estimates$grace_regime == x$grace_regime &
                           abs(estimates$gamma_switch - x$gamma_switch) < 1e-9 &
                           estimates$model_spec == x$model_spec)]
    rd_at <- function(value) z[which(abs(z$bound - value) < 1e-12), .(replicate, rd)]
    paired <- Reduce(function(a, b) merge(a, b, by = "replicate", all = TRUE),
                     list(setnames(rd_at(.001), "rd", "rd_default"),
                          setnames(rd_at(0), "rd", "rd_none"),
                          setnames(rd_at(.005), "rd", "rd_alt")))
    delta <- paired$rd_none - paired$rd_default
    alt <- paired$rd_alt - paired$rd_default
    pc <- 100 * x$den_clipped / x$n
    pct <- if (pc == 0) "0%" else if (pc < 1e-5) "<0.00001%" else sprintf("%.5f%%", pc)
    c(capitalize(x$grace_regime), sprintf("%.1f", x$gamma_switch), model_label(x$model_spec),
      paste0(comma(x$den_clipped), "/", comma(x$n)), pct,
      num(mean(delta, na.rm = TRUE), 6), num(max(abs(delta), na.rm = TRUE), 6),
      num(mean(alt, na.rm = TRUE), 6))
  })
  with_headers(rows, c("Regime", GAMMA, "Model", "Clipped denominator rows / predictions",
                       "Clipped %", paste0("Mean ", DELTA, "RD no bounds"),
                       paste0("Max |", DELTA, "RD| no bounds"),
                       paste0("Mean ", DELTA, "RD alternative")))
}

table_s7b <- function(basebounds) {
  labels <- c(default = "Default", unbounded = "Unbounded", alternative = "Alternative")
  rows <- list()
  for (gm in GAMMAS) {
    zz <- basebounds[which(abs(basebounds$gamma_switch - gm) < 1e-9)]
    default <- zz[which(zz$mode == "default")[1]]
    for (bounds in names(labels)) {
      x <- zz[which(zz$mode == bounds)]
      if (!nrow(x) && bounds == "alternative") {
        x <- zz[which(!zz$mode %in% c("default", "unbounded"))]
      }
      if (nrow(x) != 1L) stop("Expected one baseline bound row for ", gm, "/", bounds)
      rows[[length(rows) + 1L]] <- c(
        sprintf("%.1f", gm), labels[[bounds]], num(x$risk_0, 6), num(x$risk_1, 6), num(x$rd, 6),
        num(x$rd - default$rd, 9), num(x$se_rd, 6))
    }
  }
  with_headers(rows, c(GAMMA, "Bounds", "Risk 0", "Risk 1", "RD",
                       paste0(DELTA, "RD versus default"), "RD SE"))
}

table_s8a <- function(boot) {
  methods <- c(fixed_weight = "Fixed weight", refitted_bootstrap = "Refitted bootstrap")
  rows <- lapply(seq_len(nrow(boot)), function(i) {
    x <- boot[i]
    c(capitalize(x$grace_regime), methods[[x$variance_method]], as.character(as.integer(x$B)),
      estimate_mc(x, "rd_bias"), sprintf("%.4f", x$rd_mean_se), f3(x$rd_se_sd_ratio),
      coverage_ci(x), f3(x$rd_centered_coverage))
  })
  with_headers(rows, c("Regime", "Variance method", "Outer B", "RD bias (MCSE)", "Mean SE",
                       "Mean SE / SD", "Coverage (95% MC interval)", "Centered coverage"))
}

table_s8a_paired <- function(paired) {
  rows <- lapply(seq_len(nrow(paired)), function(i) {
    x <- paired[i]
    c(capitalize(x$grace_regime), as.character(as.integer(x$B)),
      paste0(num(x$refitted_minus_fixed_coverage, 3), " (", num(x$paired_mcse, 3), ")"),
      num(x$mean_refitted_minus_fixed_se, 4),
      as.character(as.integer(x$reference_optimizer_fits)),
      as.character(as.integer(x$cohorts_using_reference_optimizer)))
  })
  with_headers(rows, c("Regime", "Outer B", "Refitted minus fixed coverage (MCSE)",
                       "Mean refitted minus fixed SE", "Reference optimizer fits",
                       "Cohorts using the reference optimizer"))
}

table_s8b <- function(full) {
  rows <- lapply(seq_len(nrow(full)), function(i) {
    x <- full[i]
    c(capitalize(x$grace_regime), sprintf("%.4f", x$rd), sprintf("%.4f", x$se_rd),
      sprintf("%.4f", x$bootstrap_se_rd), f3(x$bootstrap_se_rd / x$se_rd))
  })
  with_headers(rows, c("Regime", "RD estimate", "Fixed-weight SE", "Refitted bootstrap SE",
                       "Bootstrap / fixed SE"))
}

table_s9 <- function(ext) {
  labels <- c(complex = "Complex", severe_support = "Severe support", standard = "Grace length")
  e <- ext[abs(bound - .001) < 1e-12]
  setorderv(e, c("extension", "G", "model_spec"))
  rows <- lapply(seq_len(nrow(e)), function(i) {
    x <- e[i]
    c(labels[[x$extension]], as.character(as.integer(x$G)), model_label(x$model_spec),
      as.character(as.integer(x$B)), estimate_mc(x, "risk_0_bias"),
      estimate_mc(x, "risk_1_bias"), estimate_mc(x, "rd_bias"), coverage_ci(x))
  })
  with_headers(rows, c("Extension", "G", "Model", "B", "Risk 0 bias (MCSE)",
                       "Risk 1 bias (MCSE)", "RD bias (MCSE)", "Coverage (95% MC interval)"))
}

TABLE_TITLES <- c(
  Table_2 = "Table 2. Strategy-specific risk and risk-difference bias and coverage",
  Table_3 = "Table 3. Risk-difference error and fixed-weight interval performance",
  Table_S3 = "Table S3. Baseline direct and redundant-clone implementation check",
  Table_S4A = "Table S4A. Full performance for the risk difference",
  Table_S4B = "Table S4B. Full performance for the log risk ratio",
  Table_S4C = "Table S4C. Strategy-specific risk performance across the complete grace-period grid",
  Table_S5A = "Table S5A. Overall weight summaries",
  Table_S5B = "Table S5B. Arm-and-interval risk sets at \u03b3=0.8",
  Table_S6A = "Table S6A. Intervention-risk references",
  Table_S6B = "Table S6B. Coverage bridge with estimates and intervals held fixed",
  Table_S7A = "Table S7A. Paired bounding sensitivity in the main grace-period scenarios",
  Table_S7B = "Table S7B. Baseline estimates under alternative probability bounds",
  Table_S8A = "Table S8A. Refitted subject-bootstrap coverage check",
  Table_S8A_paired = "Table S8A (paired). Refitted minus fixed-weight coverage",
  Table_S8B = "Table S8B. Representative full-size bootstrap SE comparisons",
  Table_S9 = "Table S9. Focused DGM extensions")

# Build every table whose inputs are available.
build_tables <- function() {
  read <- function(path) if (file.exists(path)) fread(path) else NULL
  perf <- read("results/revision_performance.csv")
  if (is.null(perf)) stop("Run scripts/08_summarize.R first.", call. = FALSE)
  tables <- list(Table_2 = table_2(perf), Table_3 = table_3(perf))
  original <- read("data/original_raw_smmr.csv")
  if (!is.null(original)) tables$Table_S3 <- table_s3(original)
  tables$Table_S4A <- table_s4(perf, "rd")
  tables$Table_S4B <- table_s4(perf, "log_rr")
  arm <- read("results/publication_strategy_risks.csv")
  if (!is.null(arm)) tables$Table_S4C <- table_s4c(arm)
  tables$Table_S5A <- table_s5a(perf)
  risksets <- read("results/core_current_risksets.csv")
  if (!is.null(risksets)) tables$Table_S5B <- table_s5b(risksets)
  truth <- read("data/original_truth_smmr.csv")
  if (!is.null(truth) && all(file.exists(c("results/baseline_reference.json",
                                           "results/reference_risks.json",
                                           "results/extension_reference.json")))) {
    tables$Table_S6A <- table_s6a(read_json_file("results/baseline_reference.json"),
                                  read_json_file("results/reference_risks.json"),
                                  read_json_file("results/extension_reference.json"), truth)
  }
  bridge <- read("results/publication_reference_bridge.csv")
  if (!is.null(bridge)) tables$Table_S6B <- table_s6b(bridge)
  clipping <- read("results/core_current_clipping.csv")
  estimates <- read("results/core_current_estimates.csv")
  if (!is.null(clipping) && !is.null(estimates)) tables$Table_S7A <- table_s7a(clipping, estimates)
  basebounds <- read("results/baseline_bound_sensitivity.csv")
  if (!is.null(basebounds)) tables$Table_S7B <- table_s7b(basebounds)
  boot <- read("results/bootstrap_performance.csv")
  if (!is.null(boot)) tables$Table_S8A <- table_s8a(boot)
  paired <- read("results/bootstrap_paired_comparison.csv")
  if (!is.null(paired)) tables$Table_S8A_paired <- table_s8a_paired(paired)
  full <- read("results/bootstrap_summary_n50000_B1_R500.csv")
  if (!is.null(full)) tables$Table_S8B <- table_s8b(full)
  ext <- read("results/extension_performance.csv")
  if (!is.null(ext)) tables$Table_S9 <- table_s9(ext)
  tables
}

# Optional Word file with all tables (requires the officer and flextable packages).
write_tables_docx <- function(tables, path, draft = FALSE) {
  doc <- officer::read_docx()
  if (draft) {
    doc <- officer::body_add_par(doc, "DRAFT: incomplete simulation grid", style = "Normal")
  }
  title_format <- officer::fp_text(bold = TRUE, font.size = 11, font.family = "Times New Roman")
  for (name in names(tables)) {
    ft <- flextable::flextable(as.data.frame(tables[[name]], check.names = FALSE))
    ft <- flextable::font(ft, fontname = "Times New Roman", part = "all")
    ft <- flextable::fontsize(ft, size = 9, part = "all")
    ft <- flextable::bold(ft, part = "header")
    ft <- flextable::padding(ft, padding.top = 1.5, padding.bottom = 1.5, part = "all")
    ft <- flextable::line_spacing(ft, space = 1, part = "all")
    ft <- flextable::set_table_properties(ft, layout = "autofit", width = 1)
    doc <- officer::body_add_fpar(doc, officer::fpar(officer::ftext(TABLE_TITLES[[name]],
                                                                    title_format)))
    doc <- flextable::body_add_flextable(doc, ft)
    doc <- officer::body_add_break(doc)
  }
  landscape <- officer::prop_section(
    page_size = officer::page_size(orient = "landscape", width = 8.3, height = 11.7),
    page_margins = officer::page_mar(top = .7, bottom = .7, left = .65, right = .65))
  doc <- officer::body_set_default_section(doc, landscape)
  print(doc, target = path)
  invisible(path)
}
