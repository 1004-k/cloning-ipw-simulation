# ============================================================
# 08_make_figure1.R
# Clean replacement for Figure 1 only.
# This script copies the latest manuscript_final_outputs folder if available
# and replaces Figure1_design_schematic in PNG, PDF, and EPS formats.
# No simulation is run.
# ============================================================

# ---- Locate/copy output folder ----
source_candidates <- c(
  "manuscript_final_outputs_v7",
  "manuscript_final_outputs_v6",
  "manuscript_final_outputs_v5",
  "manuscript_final_outputs_v4",
  "manuscript_final_outputs_v2",
  "manuscript_final_outputs"
)
source_dir <- source_candidates[file.exists(source_candidates)][1]
out_dir <- "manuscript_final_outputs_v9"

if (!is.na(source_dir) && !file.exists(out_dir)) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  # Copy recursively using base R so this works on Windows/macOS/Linux.
  old_files <- list.files(source_dir, recursive = TRUE, all.files = TRUE, no.. = TRUE, full.names = TRUE)
  for (ff in old_files) {
    rel <- substring(ff, nchar(source_dir) + 2L)
    target <- file.path(out_dir, rel)
    if (dir.exists(ff)) {
      dir.create(target, recursive = TRUE, showWarnings = FALSE)
    } else {
      dir.create(dirname(target), recursive = TRUE, showWarnings = FALSE)
      file.copy(ff, target, overwrite = TRUE)
    }
  }
}

dir.create(file.path(out_dir, "figures_main"), recursive = TRUE, showWarnings = FALSE)

# ---- Figure drawing helpers ----
box_grob <- function(x, y, w, h, label, fontsize = 10.5, fontface = "plain", lwd = 1.0) {
  grid::grid.rect(
    x = grid::unit(x, "npc"), y = grid::unit(y, "npc"),
    width = grid::unit(w, "npc"), height = grid::unit(h, "npc"),
    gp = grid::gpar(fill = "white", col = "black", lwd = lwd)
  )
  grid::grid.text(
    label,
    x = grid::unit(x, "npc"), y = grid::unit(y, "npc"),
    gp = grid::gpar(fontsize = fontsize, fontface = fontface, lineheight = 0.95)
  )
}

draw_arrow <- function(x0, y0, x1, y1, lwd = 1.0) {
  grid::grid.segments(
    x0 = grid::unit(x0, "npc"), y0 = grid::unit(y0, "npc"),
    x1 = grid::unit(x1, "npc"), y1 = grid::unit(y1, "npc"),
    arrow = grid::arrow(length = grid::unit(0.09, "inches"), type = "closed"),
    gp = grid::gpar(lwd = lwd, col = "black")
  )
}

draw_timeline <- function(x0, x1, y, tick_x, tick_labels) {
  grid::grid.segments(
    x0 = grid::unit(x0, "npc"), y0 = grid::unit(y, "npc"),
    x1 = grid::unit(x1, "npc"), y1 = grid::unit(y, "npc"),
    gp = grid::gpar(lwd = 1.0)
  )
  for (ii in seq_along(tick_x)) {
    grid::grid.segments(
      x0 = grid::unit(tick_x[ii], "npc"), y0 = grid::unit(y - 0.025, "npc"),
      x1 = grid::unit(tick_x[ii], "npc"), y1 = grid::unit(y + 0.025, "npc"),
      gp = grid::gpar(lwd = 1.0)
    )
    grid::grid.text(
      tick_labels[ii],
      x = grid::unit(tick_x[ii], "npc"), y = grid::unit(y - 0.060, "npc"),
      gp = grid::gpar(fontsize = 9)
    )
  }
}

make_figure1_v9 <- function() {
  grid::grid.newpage()

  # Panel headings
  grid::grid.text("A. Strategies separated at time zero", x = grid::unit(0.25, "npc"), y = grid::unit(0.93, "npc"),
                  gp = grid::gpar(fontsize = 16, fontface = "bold"))
  grid::grid.text("B. Strategies not separated at time zero", x = grid::unit(0.75, "npc"), y = grid::unit(0.93, "npc"),
                  gp = grid::gpar(fontsize = 16, fontface = "bold"))

  # Separator
  grid::grid.segments(x0 = grid::unit(0.50, "npc"), y0 = grid::unit(0.08, "npc"),
                      x1 = grid::unit(0.50, "npc"), y1 = grid::unit(0.88, "npc"),
                      gp = grid::gpar(col = "grey65", lwd = 0.8))

  # Panel A: direct implementation
  box_grob(0.25, 0.76, 0.33, 0.12, "Treatment strategy\nknown at time zero", fontsize = 11)
  draw_timeline(0.09, 0.41, 0.62, tick_x = c(0.14), tick_labels = c("t0"))
  grid::grid.text("A", x = grid::unit(0.22, "npc"), y = grid::unit(0.65, "npc"),
                  gp = grid::gpar(fontsize = 13, fontface = "bold"))
  grid::grid.text("B", x = grid::unit(0.28, "npc"), y = grid::unit(0.65, "npc"),
                  gp = grid::gpar(fontsize = 13, fontface = "bold"))
  draw_arrow(0.25, 0.70, 0.25, 0.55)
  box_grob(0.25, 0.48, 0.34, 0.13, "One analysis record\nper person", fontsize = 11)
  draw_arrow(0.25, 0.415, 0.25, 0.31)
  box_grob(0.25, 0.24, 0.36, 0.12, "Direct IPW\nfor the specified strategy contrast", fontsize = 10.5)
  grid::grid.text("Cloning would only duplicate\nan already separated contrast",
                  x = grid::unit(0.25, "npc"), y = grid::unit(0.105, "npc"),
                  gp = grid::gpar(fontsize = 10, fontface = "italic", lineheight = 0.95))

  # Panel B: cloned-data implementation
  box_grob(0.75, 0.76, 0.36, 0.12, "Eligible at time zero\ncompatible with both strategies", fontsize = 11)
  draw_timeline(0.58, 0.92, 0.62, tick_x = c(0.62, 0.86), tick_labels = c("t0", "deadline"))
  draw_arrow(0.75, 0.70, 0.75, 0.55)
  box_grob(0.75, 0.48, 0.24, 0.11, "Clone at time zero", fontsize = 11)
  draw_arrow(0.70, 0.425, 0.66, 0.32)
  draw_arrow(0.80, 0.425, 0.84, 0.32)
  box_grob(0.66, 0.25, 0.20, 0.13, "Clone A\nstrategy A", fontsize = 10.5)
  box_grob(0.84, 0.25, 0.20, 0.13, "Clone B\nstrategy B", fontsize = 10.5)
  grid::grid.text("Artificially censor a clone\nwhen its assigned strategy is ruled out",
                  x = grid::unit(0.75, "npc"), y = grid::unit(0.105, "npc"),
                  gp = grid::gpar(fontsize = 10, fontface = "italic", lineheight = 0.95))
}

save_figure1 <- function(out_base) {
  # 12 x 6 inches. PNG = 800 dpi. PDF/EPS for vector archive.
  grDevices::png(paste0(out_base, ".png"), width = 12, height = 6, units = "in", res = 800, type = "cairo")
  make_figure1_v9()
  grDevices::dev.off()

  grDevices::pdf(paste0(out_base, ".pdf"), width = 12, height = 6, useDingbats = FALSE)
  make_figure1_v9()
  grDevices::dev.off()

  grDevices::cairo_ps(paste0(out_base, ".eps"), width = 12, height = 6, onefile = FALSE, fallback_resolution = 800)
  make_figure1_v9()
  grDevices::dev.off()
}

out_base <- file.path(out_dir, "figures_main", "Figure1_design_schematic")
save_figure1(out_base)

caption <- paste0(
  "Figure 1. Design role of cloning according to strategy distinguishability at time zero. ",
  "Panel A shows a setting in which treatment strategy is already determined at time zero, ",
  "so a direct inverse-probability-weighted implementation represents the target-trial contrast without cloning. ",
  "Panel B shows a grace-period setting in which an eligible individual is initially compatible with more than one strategy; ",
  "cloned records encode this multiple initial compatibility and are artificially censored when the observed history becomes incompatible with the assigned strategy. ",
  "Cloning represents the design structure, but it does not by itself address confounding, positivity, or nuisance-model misspecification. ",
  "Abbreviation: IPW, inverse probability weighting."
)
writeLines(caption, con = file.path(out_dir, "figure1_caption_v9.txt"))

message("Done. Replaced Figure 1 in: ", normalizePath(out_dir, winslash = "/", mustWork = FALSE))
message("Files written to: ", normalizePath(file.path(out_dir, "figures_main"), winslash = "/", mustWork = FALSE))
