# ============================================================
# 06_make_figures.R
# Basic figure templates.
# Requires output from run_simulation_grid().
# ============================================================

make_output_dirs <- function(fig_dir = "figures", table_dir = "tables") {
  dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(table_dir, showWarnings = FALSE, recursive = TRUE)
}

plot_bias_by_gamma <- function(perf, fig_dir = "figures") {
  make_output_dirs(fig_dir = fig_dir)
  old_par <- par(no.readonly = TRUE)
  on.exit(par(old_par), add = TRUE)

  groups <- unique(perf[, .(family, grace_regime, implementation)])
  for (jj in seq_len(nrow(groups))) {
    fam <- groups$family[jj]
    regime <- groups$grace_regime[jj]
    impl <- groups$implementation[jj]
    dd <- perf[family == fam & grace_regime == regime & implementation == impl]
    png(file.path(fig_dir, paste0("bias_rd_", fam, "_", regime, "_", impl, ".png")), width = 3600, height = 2600, res = 600)
    par(mar = c(5, 5, 3, 2))
    specs <- unique(dd$model_spec)
    ylim <- range(dd$bias_rd, na.rm = TRUE)
    if (!all(is.finite(ylim))) ylim <- c(-0.1, 0.1)
    plot(NA, xlim = range(dd$gamma_switch), ylim = ylim,
         xlab = "Strength of prognosis-driven post-baseline behaviour",
         ylab = "Bias in risk difference",
         main = paste("Risk-difference bias:", fam, regime, impl))
    for (ii in seq_along(specs)) {
      tmp <- dd[model_spec == specs[ii]][order(gamma_switch)]
      lines(tmp$gamma_switch, tmp$bias_rd, type = "b", pch = ii)
    }
    legend("topright", legend = specs, pch = seq_along(specs), lty = 1, bty = "n")
    abline(h = 0, lty = 2)
    dev.off()
  }
}

plot_coverage_by_gamma <- function(perf, fig_dir = "figures") {
  make_output_dirs(fig_dir = fig_dir)
  groups <- unique(perf[, .(family, grace_regime, implementation)])
  for (jj in seq_len(nrow(groups))) {
    fam <- groups$family[jj]
    regime <- groups$grace_regime[jj]
    impl <- groups$implementation[jj]
    dd <- perf[family == fam & grace_regime == regime & implementation == impl]
    png(file.path(fig_dir, paste0("coverage_rd_", fam, "_", regime, "_", impl, ".png")), width = 3600, height = 2600, res = 600)
    par(mar = c(5, 5, 3, 2))
    specs <- unique(dd$model_spec)
    plot(NA, xlim = range(dd$gamma_switch), ylim = c(0, 1),
         xlab = "Strength of prognosis-driven post-baseline behaviour",
         ylab = "Coverage for risk difference",
         main = paste("Risk-difference coverage:", fam, regime, impl))
    for (ii in seq_along(specs)) {
      tmp <- dd[model_spec == specs[ii]][order(gamma_switch)]
      lines(tmp$gamma_switch, tmp$coverage_rd, type = "b", pch = ii)
    }
    legend("bottomleft", legend = specs, pch = seq_along(specs), lty = 1, bty = "n")
    abline(h = 0.95, lty = 2)
    dev.off()
  }
}

plot_ess_by_gamma <- function(perf, fig_dir = "figures") {
  make_output_dirs(fig_dir = fig_dir)
  groups <- unique(perf[, .(family, grace_regime, implementation)])
  for (jj in seq_len(nrow(groups))) {
    fam <- groups$family[jj]
    regime <- groups$grace_regime[jj]
    impl <- groups$implementation[jj]
    dd <- perf[family == fam & grace_regime == regime & implementation == impl]
    png(file.path(fig_dir, paste0("ess_", fam, "_", regime, "_", impl, ".png")), width = 3600, height = 2600, res = 600)
    par(mar = c(5, 5, 3, 2))
    specs <- unique(dd$model_spec)
    ylim <- range(dd$median_ess, na.rm = TRUE)
    if (!all(is.finite(ylim))) ylim <- c(0, 1)
    plot(NA, xlim = range(dd$gamma_switch), ylim = ylim,
         xlab = "Strength of prognosis-driven post-baseline behaviour",
         ylab = "Median effective sample size",
         main = paste("Weight ESS:", fam, regime, impl))
    for (ii in seq_along(specs)) {
      tmp <- dd[model_spec == specs[ii]][order(gamma_switch)]
      lines(tmp$gamma_switch, tmp$median_ess, type = "b", pch = ii)
    }
    legend("bottomleft", legend = specs, pch = seq_along(specs), lty = 1, bty = "n")
    dev.off()
  }
}

make_all_figures <- function(perf_path = "output_pilot/perf_smmr.csv", fig_dir = "figures") {
  if (!requireNamespace("data.table", quietly = TRUE)) stop("Install data.table first.")
  perf <- data.table::fread(perf_path)
  plot_bias_by_gamma(perf, fig_dir = fig_dir)
  plot_coverage_by_gamma(perf, fig_dir = fig_dir)
  plot_ess_by_gamma(perf, fig_dir = fig_dir)
  invisible(TRUE)
}
