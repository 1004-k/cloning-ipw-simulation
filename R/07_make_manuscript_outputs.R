# ============================================================
# 07_make_manuscript_outputs.R
# Final manuscript-ready tables and figures for SMMR CCW paper
# v7: improved Figure 1, cleaned axes, external legends, no in-image titles
# ============================================================

if (!requireNamespace("data.table", quietly = TRUE)) {
  stop("Please install data.table first: install.packages('data.table')")
}
library(data.table)

# -----------------------------
# Paths
# -----------------------------
input_dir <- "output_full_parallel_12"
out_dir <- "manuscript_final_outputs_v7"
tab_dir <- file.path(out_dir, "tables")
fig_main_dir <- file.path(out_dir, "figures_main")
fig_supp_dir <- file.path(out_dir, "figures_supplement")
audit_dir <- file.path(out_dir, "audit")

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(tab_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(fig_main_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(fig_supp_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(audit_dir, showWarnings = FALSE, recursive = TRUE)

perf_path <- file.path(input_dir, "perf_smmr.csv")
raw_path <- file.path(input_dir, "raw_smmr.csv")
truth_path <- file.path(input_dir, "truth_smmr.csv")
eq_path <- file.path(input_dir, "equivalence_check_baseline.csv")

if (!file.exists(perf_path)) stop("Missing: ", perf_path)
if (!file.exists(eq_path)) stop("Missing: ", eq_path)
if (!file.exists(truth_path)) stop("Missing: ", truth_path)

perf <- fread(perf_path)
eq <- fread(eq_path)
truth <- fread(truth_path)
raw_exists <- file.exists(raw_path)
if (raw_exists) raw <- fread(raw_path) else raw <- data.table()

# -----------------------------
# Labels and ordering
# -----------------------------
model_order <- c("rich_aligned", "omit_ltv", "baseline_only", "minimal")
model_label_map <- c(
  rich_aligned = "Rich aligned",
  omit_ltv = "Omit L(t)",
  baseline_only = "Baseline only",
  minimal = "Minimal"
)

family_label_map <- c(
  baseline = "Baseline-distinguishable",
  grace = "Grace-period"
)

clean_perf <- copy(perf)
clean_perf[, model_label := unname(model_label_map[model_spec])]
clean_perf[, family_label := unname(family_label_map[family])]
clean_perf[, gamma_label := as.character(gamma_switch)]
clean_perf[, model_index := match(model_spec, model_order)]

# ensure stable ordering
clean_perf <- clean_perf[order(family, grace_regime, implementation, gamma_switch, model_index)]

primary <- clean_perf[result_role == "primary" & implementation != "cloned_redundant_ipw"]
stress <- clean_perf[result_role == "secondary_positivity_stress"]

eq2 <- copy(eq)
eq2[, model_label := unname(model_label_map[model_spec])]
eq2[, model_index := match(model_spec, model_order)]
eq2 <- eq2[order(grace_regime, gamma_switch, model_index)]

# -----------------------------
# Tables
# -----------------------------
taxonomy <- data.table(
  setting = c(
    "Treatment A versus B assigned or initiated at time zero",
    "Sustained use after observed initiation",
    "Grace-period initiation where multiple strategies remain compatible at time zero",
    "Confirmation or refill within a prespecified window",
    "Repeated eligibility over calendar time"
  ),
  distinguishable_at_time_zero = c(
    "Yes",
    "Usually yes",
    "No",
    "Often no if eligibility precedes confirmation",
    "Not a single-baseline problem"
  ),
  recommended_implementation = c(
    "Direct joint treatment-and-censoring IPW",
    "Direct artificial-censoring IPW, with treatment weighting if treatment is observational",
    "Cloned-data artificial-censoring IPW",
    "Specify as a sustained strategy from initiation; use direct or cloned-data IPW depending on compatibility structure",
    "Sequential target-trial emulation, possibly with cloning within each trial"
  ),
  key_warning = c(
    "Cloning is usually redundant and should not be presented as a superior estimator",
    "Cloning does not solve confounding, positivity, or model misspecification",
    "Cloning represents multiple initial compatibility; it does not fix nuisance-model failures",
    "Do not shift time zero to confirmation unless the estimand is explicitly among early persisters",
    "Do not confuse repeated trials with a simple clone-censor-weight analysis"
  )
)
fwrite(taxonomy, file.path(tab_dir, "Table1_decision_taxonomy.csv"))

tab2 <- eq2[, .(
  grace_regime,
  gamma_switch,
  model_specification = model_label,
  mean_abs_rd_difference = signif(mean_abs_rd_difference, 3),
  max_abs_rd_difference = signif(max_abs_rd_difference, 3),
  mean_abs_logrr_difference = signif(mean_abs_logrr_difference, 3),
  mean_ess_direct = round(mean_ess_direct, 0),
  mean_ess_redundant_clone = round(mean_ess_redundant_clone, 0)
)]
fwrite(tab2, file.path(tab_dir, "Table2_baseline_equivalence_check.csv"))

tab3 <- primary[, .(
  family = family_label,
  grace_regime,
  gamma_switch,
  model_specification = model_label,
  truth_rd = round(truth_rd, 4),
  mean_rd = round(mean_rd, 4),
  bias_rd = round(bias_rd, 4),
  rmse_rd = round(rmse_rd, 4),
  coverage_rd = round(coverage_rd, 3),
  median_ess = round(median_ess, 0),
  median_p99_weight = round(median_p99_weight, 2),
  median_max_weight = round(median_max_weight, 2),
  n_success
)]
fwrite(tab3, file.path(tab_dir, "Table3_primary_operating_characteristics.csv"))

tab3_concise <- primary[model_spec %in% c("rich_aligned", "minimal"), .(
  family = family_label,
  grace_regime,
  gamma_switch,
  model_specification = model_label,
  bias_rd = round(bias_rd, 4),
  coverage_rd = round(coverage_rd, 3),
  median_ess = round(median_ess, 0),
  median_p99_weight = round(median_p99_weight, 2)
)]
tab3_concise <- tab3_concise[order(family, grace_regime, gamma_switch, match(model_specification, c("Rich aligned", "Minimal")))]
fwrite(tab3_concise, file.path(tab_dir, "Table3_primary_operating_characteristics_concise.csv"))

tabS1 <- stress[, .(
  family = family_label,
  grace_regime,
  gamma_switch,
  model_specification = model_label,
  truth_rd = round(truth_rd, 4),
  mean_rd = round(mean_rd, 4),
  bias_rd = round(bias_rd, 4),
  rmse_rd = round(rmse_rd, 4),
  coverage_rd = round(coverage_rd, 3),
  median_ess = round(median_ess, 0),
  median_p99_weight = round(median_p99_weight, 2),
  median_max_weight = round(median_max_weight, 2),
  n_success
)]
fwrite(tabS1, file.path(tab_dir, "TableS1_secondary_stress_operating_characteristics.csv"))

tabS2 <- data.table(
  model_specification = c("Rich aligned", "Omit L(t)", "Baseline only", "Minimal"),
  code = model_order,
  interpretation = c(
    "Rich measured-history model aligned with the observed deviation process; not an oracle true model",
    "Omits current time-varying prognosis",
    "Includes baseline covariates but no time-varying prognosis or grace-compatibility history",
    "Includes only time and assigned strategy; approximates little or no adjustment for informative deviation"
  ),
  manuscript_warning = c(
    "Describe as rich aligned, not simply correct",
    "Sensitivity to omitted time-varying prognosis",
    "Sensitivity to baseline-only nuisance adjustment",
    "Stable weights do not imply valid adjustment",
    NA_character_
  )[1:4]
)
fwrite(tabS2, file.path(tab_dir, "TableS2_model_specifications.csv"))

tabS3 <- clean_perf[, .(
  family = family_label,
  grace_regime,
  implementation,
  result_role,
  gamma_switch,
  model_specification = model_label,
  median_ess = round(median_ess, 0),
  median_p99_weight = round(median_p99_weight, 2),
  median_max_weight = round(median_max_weight, 2),
  n_success
)]
fwrite(tabS3, file.path(tab_dir, "TableS3_weight_diagnostics.csv"))

fwrite(primary, file.path(tab_dir, "primary_operating_characteristics_full_precision.csv"))
fwrite(stress, file.path(tab_dir, "secondary_stress_full_precision.csv"))
fwrite(clean_perf, file.path(tab_dir, "all_operating_characteristics_full_precision.csv"))
fwrite(eq, file.path(tab_dir, "baseline_equivalence_full_precision.csv"))
fwrite(truth, file.path(tab_dir, "truth_parameters.csv"))

# Audit
audit <- data.table(
  object = c("truth", "perf", "equivalence", "raw"),
  rows = c(nrow(truth), nrow(perf), nrow(eq), if (raw_exists) nrow(raw) else NA_integer_),
  nonfinite_rd = c(NA_integer_, sum(!is.finite(perf$mean_rd)), NA_integer_, if (raw_exists && "rd" %in% names(raw)) sum(!is.finite(raw$rd)) else NA_integer_),
  nonfinite_se_rd = c(NA_integer_, NA_integer_, NA_integer_, if (raw_exists && "se_rd" %in% names(raw)) sum(!is.finite(raw$se_rd)) else NA_integer_)
)
fwrite(audit, file.path(audit_dir, "output_audit.csv"))

# -----------------------------
# Plotting utilities
# -----------------------------
line_specs <- list(
  rich_aligned = list(lty = 1, pch = 16, col = "black", lwd = 2.0, label = "Rich aligned"),
  omit_ltv = list(lty = 5, pch = 17, col = "gray25", lwd = 1.8, label = "Omit L(t)"),
  baseline_only = list(lty = 3, pch = 15, col = "gray50", lwd = 1.8, label = "Baseline only"),
  minimal = list(lty = 4, pch = 1, col = "gray70", lwd = 1.8, label = "Minimal")
)

open_device <- function(filename, type = c("png", "pdf", "eps"), width = 7.2, height = 4.8, dpi = 800) {
  type <- match.arg(type)
  if (type == "png") {
    png(filename, width = width, height = height, units = "in", res = dpi, type = "cairo")
  } else if (type == "pdf") {
    grDevices::cairo_pdf(filename, width = width, height = height)
  } else if (type == "eps") {
    grDevices::postscript(filename, width = width, height = height, horizontal = FALSE,
                          onefile = FALSE, paper = "special")
  }
}

save_all_formats <- function(base_path, draw_fun, width = 7.2, height = 4.8, dpi = 800) {
  open_device(paste0(base_path, ".png"), "png", width, height, dpi)
  draw_fun()
  dev.off()
  open_device(paste0(base_path, ".pdf"), "pdf", width, height, dpi)
  draw_fun()
  dev.off()
  open_device(paste0(base_path, ".eps"), "eps", width, height, dpi)
  draw_fun()
  dev.off()
}

fmt_num <- function(x, digits) formatC(x, format = "f", digits = digits)

fmt_k <- function(x) {
  ifelse(abs(x) >= 1000, paste0(round(x / 1000), "k"), as.character(round(x)))
}

panel_plot <- function(dd, yvar, title, ylab, y_limits = NULL, y_ref = NULL,
                       y_axis_type = c("auto", "bias", "coverage", "ess", "weight"),
                       show_legend = FALSE) {
  y_axis_type <- match.arg(y_axis_type)
  x <- sort(unique(dd$gamma_switch))
  y <- dd[[yvar]]
  if (is.null(y_limits)) {
    rng <- range(c(y, y_ref), na.rm = TRUE)
    if (!all(is.finite(rng))) rng <- c(0, 1)
    pad <- diff(rng) * 0.12
    if (!is.finite(pad) || pad == 0) pad <- 0.05
    y_limits <- c(rng[1] - pad, rng[2] + pad)
  }
  plot(NA, xlim = range(x), ylim = y_limits, xlab = "Deviation pressure (gamma)",
       ylab = ylab, axes = FALSE, frame.plot = TRUE, main = title,
       cex.main = 1.15, cex.lab = 1.0)
  axis(1, at = x, labels = fmt_num(x, 1), cex.axis = 0.85)

  if (y_axis_type == "coverage") {
    at <- c(0, 0.25, 0.50, 0.75, 0.95, 1.00)
    at <- at[at >= y_limits[1] & at <= y_limits[2]]
    axis(2, at = at, labels = fmt_num(at, 2), las = 1, cex.axis = 0.78)
  } else if (y_axis_type == "ess") {
    at <- pretty(y_limits, n = 4)
    axis(2, at = at, labels = fmt_k(at), las = 1, cex.axis = 0.78)
  } else if (y_axis_type == "weight") {
    at <- pretty(y_limits, n = 4)
    axis(2, at = at, labels = fmt_num(at, 1), las = 1, cex.axis = 0.78)
  } else {
    at <- pretty(y_limits, n = 5)
    dig <- if (max(abs(at), na.rm = TRUE) < 0.2) 3 else 2
    axis(2, at = at, labels = fmt_num(at, dig), las = 1, cex.axis = 0.78)
  }
  grid(nx = NA, ny = NULL, col = "gray90", lty = 1)

  if (!is.null(y_ref)) {
    abline(h = y_ref, lty = 2, col = "gray45", lwd = 1.1)
  }

  for (m in model_order) {
    tmp <- dd[model_spec == m][order(gamma_switch)]
    if (nrow(tmp) == 0) next
    sp <- line_specs[[m]]
    lines(tmp$gamma_switch, tmp[[yvar]], type = "b",
          lty = sp$lty, pch = sp$pch, col = sp$col, lwd = sp$lwd, cex = 0.8)
  }
}

draw_common_legend <- function() {
  par(mar = c(0, 0, 0, 0))
  plot.new()
  x0 <- 0.16
  xs <- c(x0, x0 + 0.24, x0 + 0.48, x0 + 0.72)
  y <- 0.52
  for (i in seq_along(model_order)) {
    m <- model_order[i]
    sp <- line_specs[[m]]
    segments(xs[i], y, xs[i] + 0.055, y, lty = sp$lty, col = sp$col, lwd = sp$lwd)
    points(xs[i] + 0.0275, y, pch = sp$pch, col = sp$col, cex = 0.8)
    text(xs[i] + 0.07, y, sp$label, adj = c(0, 0.5), cex = 0.9)
  }
}

layout_2x2_legend <- function() {
  layout(matrix(c(1,2,3,4,5,5), nrow = 3, byrow = TRUE),
         heights = c(1, 1, 0.16))
}

# -----------------------------
# Figure 1: simplified schematic
# -----------------------------
draw_box <- function(x0, y0, x1, y1, label, cex = 0.83, fill = "gray96", lwd = 1) {
  rect(x0, y0, x1, y1, col = fill, border = "black", lwd = lwd)
  lines <- strwrap(label, width = 28)
  text((x0 + x1)/2, (y0 + y1)/2, paste(lines, collapse = "\n"), cex = cex)
}

draw_arrow <- function(x0, y0, x1, y1) {
  arrows(x0, y0, x1, y1, length = 0.08, angle = 20, lwd = 1.1)
}

draw_figure1 <- function() {
  par(mar = c(0.6, 0.6, 0.6, 0.6))
  plot.new()
  plot.window(xlim = c(0, 1), ylim = c(0, 1))

  # Panel headers
  text(0.25, 0.94, "A. Strategies distinguishable at time zero", font = 2, cex = 1.05)
  text(0.75, 0.94, "B. Strategies not distinguishable at time zero", font = 2, cex = 1.05)

  # Panel A
  segments(0.07, 0.64, 0.44, 0.64, lwd = 1)
  segments(0.11, 0.61, 0.11, 0.67, lwd = 1)
  text(0.11, 0.57, "t0", cex = 0.83)
  draw_box(0.08, 0.69, 0.43, 0.80, "Observed initiators separated at t0", cex = 0.78)
  segments(0.255, 0.69, 0.255, 0.80, lwd = 1)
  text(0.17, 0.745, "A", cex = 0.95)
  text(0.34, 0.745, "B", cex = 0.95)
  draw_arrow(0.255, 0.69, 0.255, 0.51)
  draw_box(0.09, 0.37, 0.42, 0.51, "Direct IPW for sustained-strategy contrast", cex = 0.78)
  text(0.255, 0.25, "Cloning can be redundant", font = 3, cex = 0.84)

  # Panel B
  segments(0.57, 0.64, 0.94, 0.64, lwd = 1)
  segments(0.61, 0.61, 0.61, 0.67, lwd = 1)
  text(0.61, 0.57, "t0", cex = 0.83)
  segments(0.80, 0.61, 0.80, 0.67, lwd = 1, lty = 2)
  text(0.80, 0.57, "deadline", cex = 0.78)
  draw_box(0.56, 0.70, 0.88, 0.82, "Eligible at t0; compatible with multiple strategies", cex = 0.76)
  draw_arrow(0.67, 0.70, 0.63, 0.51)
  draw_arrow(0.77, 0.70, 0.85, 0.51)
  draw_box(0.56, 0.37, 0.72, 0.51, "Clone assigned to strategy A", cex = 0.76)
  draw_box(0.72, 0.37, 0.94, 0.51, "Clone assigned to strategy B", cex = 0.76)
  text(0.75, 0.25, "Cloning represents multiple initial compatibility", cex = 0.84)
  text(0.75, 0.20, "but does not fix nuisance-model failure", font = 3, cex = 0.76)

  # Minimal note
  text(0.5, 0.07, "Detailed strategy definitions and censoring rules are provided in the Methods and caption.", cex = 0.72)
}

save_all_formats(file.path(fig_main_dir, "Figure1_design_schematic"), draw_figure1, width = 7.2, height = 4.2, dpi = 800)

# -----------------------------
# Figure 2: primary bias/coverage
# -----------------------------
draw_figure2 <- function() {
  layout_2x2_legend()
  par(mar = c(4.0, 4.0, 2.0, 1.2), oma = c(0, 0, 0, 0))

  b <- primary[family == "baseline"]
  g <- primary[family == "grace" & grace_regime == "stable"]

  bias_lim <- range(c(b$bias_rd, g$bias_rd, 0), na.rm = TRUE)
  bias_pad <- diff(bias_lim) * 0.12
  if (bias_pad == 0) bias_pad <- 0.01
  bias_lim <- bias_lim + c(-bias_pad, bias_pad)

  panel_plot(b, "bias_rd", "A. Baseline-distinguishable: RD bias", "Bias",
             y_limits = bias_lim, y_ref = 0, y_axis_type = "bias")
  panel_plot(g, "bias_rd", "B. Grace-period: RD bias", "Bias",
             y_limits = bias_lim, y_ref = 0, y_axis_type = "bias")
  panel_plot(b, "coverage_rd", "C. Baseline-distinguishable: RD coverage", "Coverage",
             y_limits = c(0, 1.02), y_ref = 0.95, y_axis_type = "coverage")
  panel_plot(g, "coverage_rd", "D. Grace-period: RD coverage", "Coverage",
             y_limits = c(0, 1.02), y_ref = 0.95, y_axis_type = "coverage")
  draw_common_legend()
}
save_all_formats(file.path(fig_main_dir, "Figure2_primary_bias_coverage"), draw_figure2, width = 7.2, height = 4.8, dpi = 800)

# -----------------------------
# Figure 3: ESS and p99 diagnostics
# -----------------------------
draw_figure3 <- function() {
  layout_2x2_legend()
  par(mar = c(4.0, 4.2, 2.0, 1.2), oma = c(0, 0, 0, 0))

  b <- primary[family == "baseline"]
  g <- primary[family == "grace" & grace_regime == "stable"]

  panel_plot(b, "median_ess", "A. Baseline-distinguishable: ESS", "Median ESS",
             y_axis_type = "ess")
  panel_plot(g, "median_ess", "B. Grace-period: ESS", "Median ESS",
             y_axis_type = "ess")
  panel_plot(b, "median_p99_weight", "C. Baseline-distinguishable: p99 weight", "Median p99 weight",
             y_axis_type = "weight")
  panel_plot(g, "median_p99_weight", "D. Grace-period: p99 weight", "Median p99 weight",
             y_axis_type = "weight")
  draw_common_legend()
}
save_all_formats(file.path(fig_main_dir, "Figure3_weight_diagnostics"), draw_figure3, width = 7.2, height = 4.8, dpi = 800)

# -----------------------------
# Supplementary Figure S1: stress
# -----------------------------
draw_figureS1 <- function() {
  layout_2x2_legend()
  par(mar = c(4.0, 4.2, 2.0, 1.2), oma = c(0, 0, 0, 0))
  s <- stress
  panel_plot(s, "bias_rd", "A. Stress scenario: RD bias", "Bias",
             y_ref = 0, y_axis_type = "bias")
  panel_plot(s, "coverage_rd", "B. Stress scenario: RD coverage", "Coverage",
             y_limits = c(0, 1.02), y_ref = 0.95, y_axis_type = "coverage")
  panel_plot(s, "median_ess", "C. Stress scenario: ESS", "Median ESS",
             y_axis_type = "ess")
  panel_plot(s, "median_p99_weight", "D. Stress scenario: p99 weight", "Median p99 weight",
             y_axis_type = "weight")
  draw_common_legend()
}
save_all_formats(file.path(fig_supp_dir, "FigureS1_secondary_stress_scenario"), draw_figureS1, width = 7.2, height = 4.8, dpi = 800)

# -----------------------------
# Supplementary Figure S2: log RR bias/coverage
# -----------------------------
draw_figureS2 <- function() {
  layout_2x2_legend()
  par(mar = c(4.0, 4.2, 2.0, 1.2), oma = c(0, 0, 0, 0))
  b <- primary[family == "baseline"]
  g <- primary[family == "grace" & grace_regime == "stable"]

  bias_lim <- range(c(b$bias_log_rr, g$bias_log_rr, 0), na.rm = TRUE)
  bias_pad <- diff(bias_lim) * 0.12
  if (bias_pad == 0) bias_pad <- 0.01
  bias_lim <- bias_lim + c(-bias_pad, bias_pad)

  panel_plot(b, "bias_log_rr", "A. Baseline-distinguishable: log RR bias", "Bias",
             y_limits = bias_lim, y_ref = 0, y_axis_type = "bias")
  panel_plot(g, "bias_log_rr", "B. Grace-period: log RR bias", "Bias",
             y_limits = bias_lim, y_ref = 0, y_axis_type = "bias")
  panel_plot(b, "coverage_log_rr", "C. Baseline-distinguishable: log RR coverage", "Coverage",
             y_limits = c(0, 1.02), y_ref = 0.95, y_axis_type = "coverage")
  panel_plot(g, "coverage_log_rr", "D. Grace-period: log RR coverage", "Coverage",
             y_limits = c(0, 1.02), y_ref = 0.95, y_axis_type = "coverage")
  draw_common_legend()
}
save_all_formats(file.path(fig_supp_dir, "FigureS2_log_risk_ratio_operating_characteristics"), draw_figureS2, width = 7.2, height = 4.8, dpi = 800)

# -----------------------------
# Captions
# -----------------------------
captions <- c(
"Figure 1. Target-trial strategy structure and implementation choice. Panel A shows a setting where strategies are distinguishable at time zero, such as initiating treatment A versus treatment B. Direct inverse probability weighting can estimate the sustained-strategy contrast, and cloning is often a redundant data restructuring. Panel B shows a grace-period setting where eligible individuals may remain compatible with multiple strategies at time zero. Cloned-data artificial-censoring weighting represents this multiple initial compatibility, but it does not by itself solve confounding, positivity problems, or nuisance-model misspecification.",
"",
"Figure 2. Primary operating characteristics for fixed-time risk-difference estimation. Panels A and C show the baseline-distinguishable setting using the recommended direct implementation. Panels B and D show the grace-period setting using the cloned-data implementation. Bias is the Monte Carlo mean risk-difference estimate minus the target risk difference. Coverage is empirical coverage of nominal 95% confidence intervals. The horizontal dashed line marks zero bias or 95% coverage.",
"",
"Figure 3. Weight diagnostics in the primary scenarios. Panels A and C show the baseline-distinguishable setting. Panels B and D show the grace-period setting. Effective sample size was calculated using Kish's formula from the final analysis weights. The 99th percentile of the weights summarizes tail behaviour. Stable weights under sparse adjustment should not be interpreted as valid adjustment.",
"",
"Supplementary Figure S1. Secondary stress scenario with stronger deviation pressure and reduced effective sample size. Panels show risk-difference bias, risk-difference coverage, median effective sample size, and the 99th percentile of the analysis weights.",
"",
"Supplementary Figure S2. Secondary log risk-ratio operating characteristics in the primary scenarios. Panels show log risk-ratio bias and coverage for the baseline-distinguishable and grace-period settings."
)
writeLines(captions, file.path(out_dir, "figure_captions.txt"))

# -----------------------------
# Final messages
# -----------------------------
cat("Completed SMMR final manuscript outputs v7.\n")
cat("Output folder:", normalizePath(out_dir), "\n")
cat("Main tables:", normalizePath(tab_dir), "\n")
cat("Main figures:", normalizePath(fig_main_dir), "\n")
cat("Supplementary figures:", normalizePath(fig_supp_dir), "\n")
