# Figures 1-3 and S1-S2 (grayscale line art) from the saved summaries.

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})

FIGURE_STYLES <- data.table(
  model_spec = c("rich_aligned", "phase_specific", "oracle", "baseline_only", "minimal"),
  label = c("Pooled rich", "Phase-specific", "Oracle", "Baseline-only",
            "Minimal (unit censoring weights)"),
  colour = c("black", "grey38", "grey10", "grey55", "grey15"),
  shape = c(21, 22, 24, 23, 4),
  linetype = c("solid", "dashed", "dotted", "dotdash", "5212"))
FIGURE_CORE <- c("rich_aligned", "phase_specific", "oracle")
GAMMA_LABEL <- "Switching coefficient \u03b3"

# Sizes are given in printer's points and converted to ggplot2 units.
lw <- function(pt) pt / (ggplot2::.pt * 72 / 96)
text_size <- function(pt) pt / ggplot2::.pt
point_size <- function(pt) pt / ggplot2::.pt

# Default axis labels, with a typographic minus sign for negative values.
minus_labels <- function(x) {
  out <- format(x, trim = TRUE, justify = "left")
  out[is.na(x)] <- NA
  sub("^-", "\u2212", out)
}

figure_font <- function() {
  families <- unique(systemfonts::system_fonts()$family)
  for (family in c("Arial", "Liberation Sans", "Helvetica")) {
    if (family %in% families) return(family)
  }
  "sans"
}

theme_figure <- function(family) {
  theme_classic(base_size = 10, base_family = family) +
    theme(axis.line = element_line(colour = "black", linewidth = lw(.7)),
          axis.ticks = element_line(colour = "black", linewidth = lw(.7)),
          axis.text = element_text(size = 9, colour = "black"),
          axis.title = element_text(size = 10),
          legend.title = element_blank(),
          legend.text = element_text(size = 9),
          legend.key.width = unit(2.4, "lines"),
          legend.key.height = unit(.9, "lines"),
          legend.spacing.x = unit(4, "pt"),
          legend.margin = margin(0, 0, 0, 0),
          legend.background = element_blank(),
          plot.tag = element_text(size = 12, face = "bold"),
          plot.background = element_rect(fill = "white", colour = NA),
          panel.background = element_rect(fill = "white", colour = NA))
}

# Identical scales in every panel, so that patchwork collects a single legend.
# Filled markers use the line colour for both outline and fill; legend entries
# are listed column by column.
model_scales <- function(specs, ncol, lines = TRUE) {
  s <- FIGURE_STYLES[match(specs, model_spec)]
  guide <- guide_legend(ncol = ncol, byrow = FALSE)
  out <- list(
    scale_colour_manual(values = setNames(s$colour, s$model_spec), labels = s$label,
                        breaks = s$model_spec, drop = FALSE, guide = guide),
    scale_fill_manual(values = setNames(s$colour, s$model_spec), labels = s$label,
                      breaks = s$model_spec, drop = FALSE, guide = guide),
    scale_shape_manual(values = setNames(s$shape, s$model_spec), labels = s$label,
                       breaks = s$model_spec, drop = FALSE, guide = guide))
  if (lines) {
    out <- c(out, list(scale_linetype_manual(values = setNames(s$linetype, s$model_spec),
                                             labels = s$label, breaks = s$model_spec,
                                             drop = FALSE, guide = guide)))
  }
  out
}

model_factor <- function(x, specs) factor(x, levels = specs)

# Figure 1: direct and cloned representations of compatible histories (schematic).
figure_1 <- function(family) {
  base <- function(labels) {
    ggplot() +
      geom_vline(xintercept = 0:3, colour = "grey88", linewidth = lw(.5)) +
      scale_x_continuous("Interval", limits = c(-.1, 3.25), breaks = 0:3, expand = c(0, 0)) +
      scale_y_continuous(NULL, limits = c(-.4, 2.4), breaks = 0:2, labels = labels,
                         expand = c(0, 0)) +
      theme_figure(family)
  }
  segment <- function(x, xend, y, colour = "black", linetype = "solid") {
    annotate("segment", x = x, xend = xend, y = y, yend = y, colour = colour,
             linetype = linetype, linewidth = lw(1.7))
  }
  cross <- function(x, y) {
    annotate("point", x = x, y = y, shape = 4, size = point_size(9), stroke = 1.1)
  }
  label <- function(x, y, text, pt) {
    annotate("text", x = x, y = y, label = text, hjust = 0, vjust = 0, size = text_size(pt),
             family = family)
  }
  a <- base(c("Incompatible copy", "Compatible record", "Observed history")) +
    segment(0, 3, 2) + segment(0, 3, 1) + cross(0, 0) +
    label(.10, 2.13, "Drug 0 starts", 9) + label(.10, 1.13, "Strategy 0", 9) +
    label(.14, .10, "Strategy 1 censored at time zero", 8.5)
  b <- base(c("Strategy 1 record", "Strategy 0 record", "Observed history")) +
    segment(0, 2, 2, "grey55") + segment(2, 3, 2) + segment(0, 2, 1) + cross(2, 1) +
    segment(0, 3, 0, linetype = "dashed") +
    label(.05, 2.13, "Waiting", 9) + label(1.83, 2.13, "Drug 1 starts", 9) +
    label(.06, 1.13, "Compatible until initiation", 8.5) +
    label(.10, .13, "Compatible follow-up continues", 8.5)
  (a | b) + plot_annotation(tag_levels = "A")
}

# Figures 2 and S1: arm-risk and RD bias with +/-1.96 MCSE, and RD coverage
# with Wilson Monte Carlo intervals, for the three principal models.
figure_grace_performance <- function(perf, regime, family) {
  d <- perf[which(perf$family == "grace" & perf$grace_regime == regime &
                    perf$model_spec %in% FIGURE_CORE)]
  metrics <- list(c("risk_0_bias", "Bias in strategy 0 risk"),
                  c("risk_1_bias", "Bias in strategy 1 risk"),
                  c("rd_bias", "Bias in risk difference"),
                  c("rd_coverage", "95% interval coverage"))
  panels <- lapply(metrics, function(m) {
    coverage <- endsWith(m[1], "coverage")
    z <- data.table(model_spec = model_factor(d$model_spec, FIGURE_CORE),
                    x = d$gamma_switch + (match(d$model_spec, FIGURE_CORE) - 2) * .008,
                    y = d[[m[1]]])
    if (coverage) {
      z[, `:=`(lo = d$rd_coverage_mc_low, hi = d$rd_coverage_mc_high)]
    } else {
      half <- 1.96 * d[[paste0(m[1], "_mcse")]]
      z[, `:=`(lo = y - half, hi = y + half)]
    }
    setorder(z, model_spec, x)
    p <- ggplot(z, aes(x, y, colour = model_spec, fill = model_spec, shape = model_spec,
                       linetype = model_spec, group = model_spec)) +
      geom_hline(yintercept = if (coverage) .95 else 0, colour = "grey60", linewidth = lw(.8),
                 linetype = "dashed") +
      geom_errorbar(aes(ymin = lo, ymax = hi), width = .018, linewidth = lw(1.3),
                    linetype = "solid", show.legend = FALSE) +
      geom_line(linewidth = lw(1.3)) +
      geom_point(size = point_size(5)) +
      scale_x_continuous(GAMMA_LABEL, breaks = c(0, .4, .8), limits = c(-.04, .84),
                         expand = c(0, 0)) +
      model_scales(FIGURE_CORE, ncol = 3) +
      labs(y = m[2]) +
      theme_figure(family)
    if (coverage) {
      p + scale_y_continuous(labels = minus_labels, limits = c(.65, 1.01), expand = c(0, 0),
                             oob = scales::oob_keep)
    } else {
      p + scale_y_continuous(labels = minus_labels)
    }
  })
  wrap_plots(panels, ncol = 2) +
    plot_layout(guides = "collect") +
    plot_annotation(tag_levels = "A") &
    theme(legend.position = "bottom")
}

# Figure 3: arm-and-interval relative ESS (median across arms and replicates)
# and RD bias against median 99th-percentile weights at gamma = 0.8.
figure_3 <- function(perf, risksets, family) {
  all_specs <- FIGURE_STYLES$model_spec
  ess_panel <- function(regime) {
    r <- risksets[which(risksets$grace_regime == regime &
                          abs(risksets$gamma_switch - .8) < 1e-9 &
                          risksets$model_spec %in% FIGURE_CORE)]
    med <- r[, .(relative_ess = median(relative_ess, na.rm = TRUE)), by = .(model_spec, t)]
    med[, model_spec := model_factor(model_spec, FIGURE_CORE)]
    setorder(med, model_spec, t)
    at_risk <- r[model_spec == "rich_aligned" & t == 20,
                 .(n = median(n_risk, na.rm = TRUE)), keyby = analysis_strategy]
    note <- paste0("Median at-risk N at t=20:\n",
                   paste0("g=", at_risk$analysis_strategy, ": ", comma_int(at_risk$n),
                          collapse = ", "))
    ggplot(med, aes(t, relative_ess, colour = model_spec, linetype = model_spec,
                    group = model_spec)) +
      geom_vline(xintercept = 4, colour = "grey70", linetype = "dotted", linewidth = lw(.7)) +
      geom_line(linewidth = lw(1.2)) +
      geom_point(data = med[t %in% c(1, 4, 8, 12, 16, 20)],
                 aes(shape = model_spec, fill = model_spec), size = point_size(4)) +
      annotation_custom(grid::textGrob(note, x = unit(.02, "npc"), y = unit(.05, "npc"),
                                       hjust = 0, vjust = 0,
                                       gp = grid::gpar(fontsize = 8, fontfamily = family))) +
      scale_x_continuous("Interval", breaks = c(1, 4, 8, 12, 16, 20)) +
      scale_y_continuous("Risk-set relative ESS", limits = c(0, 1.03), breaks = seq(0, 1, .2),
                         expand = c(0, 0)) +
      model_scales(FIGURE_CORE, ncol = 2) +
      guides(colour = "none", fill = "none", shape = "none", linetype = "none") +
      theme_figure(family)
  }
  weight_panel <- function(regime) {
    z <- perf[which(perf$family == "grace" & perf$grace_regime == regime &
                      abs(perf$gamma_switch - .8) < 1e-9 & perf$model_spec %in% all_specs)]
    z <- data.table(model_spec = model_factor(z$model_spec, all_specs),
                    x = z$median_p99_weight, y = z$rd_bias)
    ggplot(z, aes(x, y, colour = model_spec, fill = model_spec, shape = model_spec)) +
      geom_hline(yintercept = 0, colour = "grey60", linewidth = lw(.8), linetype = "dashed") +
      geom_point(size = point_size(7)) +
      scale_x_continuous(labels = minus_labels) +
      scale_y_continuous(labels = minus_labels) +
      labs(x = "Median 99th percentile weight", y = "Risk-difference bias") +
      model_scales(all_specs, ncol = 2, lines = FALSE) +
      theme_figure(family)
  }
  (ess_panel("stable") | ess_panel("stress")) /
    (weight_panel("stable") | weight_panel("stress")) +
    plot_layout(guides = "collect") +
    plot_annotation(tag_levels = "A") &
    theme(legend.position = "bottom", legend.key.width = unit(1.2, "lines"))
}

# Figure S2: log risk ratio bias and coverage for every model specification.
figure_s2 <- function(perf, family) {
  all_specs <- FIGURE_STYLES$model_spec
  cells <- list(c("baseline", "not_applicable"), c("grace", "stable"), c("grace", "stress"))
  panel <- function(cell, metric) {
    coverage <- metric == "log_rr_coverage"
    z <- perf[which(perf$family == cell[1] & perf$grace_regime == cell[2] &
                      perf$model_spec %in% all_specs &
                      perf$implementation != "cloned_redundant_ipw")]
    z <- data.table(model_spec = model_factor(z$model_spec, all_specs),
                    x = z$gamma_switch, y = z[[metric]])
    setorder(z, model_spec, x)
    p <- ggplot(z, aes(x, y, colour = model_spec, fill = model_spec, shape = model_spec,
                       linetype = model_spec, group = model_spec)) +
      geom_hline(yintercept = if (coverage) .95 else 0, colour = "grey60", linewidth = lw(.7),
                 linetype = "dashed") +
      geom_line(linewidth = lw(1.1)) +
      geom_point(size = point_size(4)) +
      scale_x_continuous(GAMMA_LABEL, breaks = c(0, .4, .8), limits = c(-.03, .83),
                         expand = c(0, 0)) +
      labs(y = if (coverage) "95% interval coverage" else "Bias in log risk ratio") +
      model_scales(all_specs, ncol = 2) +
      theme_figure(family)
    if (coverage) {
      p + scale_y_continuous(labels = minus_labels, limits = c(-.03, 1.01), expand = c(0, 0),
                             oob = scales::oob_keep)
    } else {
      p + scale_y_continuous(labels = minus_labels)
    }
  }
  panels <- c(lapply(cells, panel, metric = "log_rr_bias"),
              lapply(cells, panel, metric = "log_rr_coverage"))
  wrap_plots(panels, ncol = 3) +
    plot_layout(guides = "collect") +
    plot_annotation(tag_levels = "A") &
    theme(legend.position = "bottom")
}

comma_int <- function(x) formatC(as.numeric(x), format = "f", digits = 0, big.mark = ",")

FIGURE_SIZES <- list(Figure_1 = c(7.2, 3.2), Figure_2 = c(7.2, 5.7), Figure_S1 = c(7.2, 5.7),
                     Figure_3 = c(7.2, 5.9), Figure_S2 = c(7.6, 5.3))

# Vector PDF (embedded fonts), optional SVG, a 180-dpi preview PNG, and
# 1200-dpi PNG and LZW-compressed TIFF files.
save_figure <- function(plot, name, out_dir, hires = TRUE) {
  size <- FIGURE_SIZES[[name]]
  # Each file is written under a temporary name and renamed when complete.
  render <- function(ext, open_device) {
    final <- file.path(out_dir, paste0(name, ext))
    temp <- file.path(out_dir, paste0(".", name, "_partial", ext))
    open_device(temp)
    device <- grDevices::dev.cur()
    tryCatch(print(plot), error = function(e) {
      grDevices::dev.off(device)
      unlink(temp)
      stop(e)
    })
    grDevices::dev.off(device)
    file.rename(temp, final)
    invisible(final)
  }
  if (isTRUE(capabilities("cairo"))) {
    render(".pdf", function(f) grDevices::cairo_pdf(f, width = size[1], height = size[2]))
  } else {
    message("Cairo graphics are unavailable in this R build; the PDF version was skipped.")
  }
  if (requireNamespace("svglite", quietly = TRUE)) {
    render(".svg", function(f) svglite::svglite(f, width = size[1], height = size[2]))
  }
  render("_preview.png", function(f) {
    ragg::agg_png(f, width = size[1], height = size[2], units = "in", res = 180,
                  background = "white")
  })
  if (hires) {
    render(".png", function(f) {
      ragg::agg_png(f, width = size[1], height = size[2], units = "in", res = 1200,
                    background = "white")
    })
    render(".tif", function(f) {
      ragg::agg_tiff(f, width = size[1], height = size[2], units = "in", res = 1200,
                     background = "white", compression = "lzw")
    })
  }
  cat("Exported", name, "\n")
}

build_figures <- function(perf, risksets, family = figure_font()) {
  list(Figure_1 = figure_1(family),
       Figure_2 = figure_grace_performance(perf, "stable", family),
       Figure_S1 = figure_grace_performance(perf, "stress", family),
       Figure_3 = figure_3(perf, risksets, family),
       Figure_S2 = figure_s2(perf, family))
}
