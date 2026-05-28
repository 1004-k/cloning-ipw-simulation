# ============================================================
# run_after_pilot_make_outputs.R
# Generate tables and figures after a pilot or full run.
# Change paths if using full output.
# ============================================================

source("R/00_packages_config.R")
source("R/05_make_tables.R")
source("R/06_make_figures.R")
source("R/07_export_tables.R")

perf_path <- "output_pilot/perf_smmr.csv"
equivalence_path <- "output_pilot/equivalence_check_baseline.csv"

export_manuscript_tables(perf_path = perf_path, equivalence_path = equivalence_path, table_dir = "tables")
make_all_figures(perf_path = perf_path, fig_dir = "figures")
