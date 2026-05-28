# ============================================================
# run_make_outputs.R
# Recreate manuscript-ready tables and figures from the
# included precomputed simulation outputs.
#
# Tables and all figures except Figure 1:
#   R/07_make_manuscript_outputs.R
#
# Figure 1 only:
#   R/08_make_figure1.R
# ============================================================

repo_root <- getwd()
input_dir <- file.path(repo_root, "output_full_parallel_12")
dir.create(input_dir, showWarnings = FALSE, recursive = TRUE)

file.copy(file.path("data", "precomputed", "perf_smmr.csv"),
          file.path(input_dir, "perf_smmr.csv"), overwrite = TRUE)
file.copy(file.path("data", "precomputed", "raw_smmr.csv"),
          file.path(input_dir, "raw_smmr.csv"), overwrite = TRUE)
file.copy(file.path("data", "precomputed", "truth_smmr.csv"),
          file.path(input_dir, "truth_smmr.csv"), overwrite = TRUE)
file.copy(file.path("data", "precomputed", "equivalence_check_baseline.csv"),
          file.path(input_dir, "equivalence_check_baseline.csv"), overwrite = TRUE)

source(file.path("R", "07_make_manuscript_outputs.R"), local = FALSE)
source(file.path("R", "08_make_figure1.R"), local = FALSE)

message("Done. Manuscript-ready outputs are in manuscript_final_outputs_v9/")
message("Tables and Figures 2+ come from R/07_make_manuscript_outputs.R")
message("Figure 1 comes from R/08_make_figure1.R")
