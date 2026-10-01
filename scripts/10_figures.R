# Figures 1-3 and S1-S2 from the saved summaries.
# Usage: Rscript scripts/10_figures.R [--draft] [--only Figure_2] [--no-hires]
#   --draft     allowed for summaries of an incomplete grid; writes to output/figures_draft/
#   --only      export a single figure
#   --no-hires  skip the 1200-dpi PNG and TIFF files
# Output: output/figures/<name>.pdf, .svg (if svglite is installed),
# _preview.png (180 dpi), .png and .tif (1200 dpi, LZW-compressed).
source("R/setup.R")
source("R/figures.R")

args <- script_args()
draft <- "--draft" %in% args
hires <- !"--no-hires" %in% args
only <- if ("--only" %in% args) args[[match("--only", args) + 1L]] else NULL
if (!is.null(only) && !only %in% names(FIGURE_SIZES)) {
  stop("--only must be one of: ", paste(names(FIGURE_SIZES), collapse = ", "), call. = FALSE)
}

require_files(c("results/validation_summary.json", "results/revision_performance.csv",
                "results/core_current_risksets.csv"))
partial <- isTRUE(read_json_file("results/validation_summary.json")$partial)
if (partial && !draft) {
  stop("Complete the planned simulations before final figure export (or use --draft).",
       call. = FALSE)
}
out_dir <- if (draft) "output/figures_draft" else "output/figures"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

family <- figure_font()
cat("Figure font:", family, "\n")
figures <- build_figures(fread("results/revision_performance.csv"),
                         fread("results/core_current_risksets.csv"), family)
for (name in names(figures)) {
  if (is.null(only) || name == only) save_figure(figures[[name]], name, out_dir, hires)
}
cat("Figure exports:", out_dir, "\n")
