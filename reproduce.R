# Reproduce the analysis. Replicate-level outputs are saved one file per
# cohort, so an interrupted run resumes where it stopped.
#
#   Rscript reproduce.R --summaries-only          summaries, tables and figures from saved results
#   Rscript reproduce.R --all --workers 4         also run every missing simulation
#   Rscript reproduce.R --all --references        also recompute the reference risks
#
# Options:
#   --references  recompute the intervention-risk references (scripts/01) and the
#                 independent check (scripts/validate_reference.R)
#   --workers N   parallel worker processes for the simulations (default 4)
#   --partial     summarize an incomplete grid; tables and figures are written as drafts

args <- commandArgs(trailingOnly = TRUE)
known <- c("--summaries-only", "--all", "--references", "--workers", "--partial")
flags <- args[startsWith(args, "--")]
if (length(setdiff(flags, known))) {
  stop("Unknown option(s): ", paste(setdiff(flags, known), collapse = " "), call. = FALSE)
}
summaries_only <- "--summaries-only" %in% args
run_all <- "--all" %in% args
if (summaries_only == run_all) {
  stop("Choose exactly one of --summaries-only or --all.", call. = FALSE)
}
references <- "--references" %in% args
partial <- "--partial" %in% args
workers <- if ("--workers" %in% args) as.integer(args[[match("--workers", args) + 1L]]) else 4L
if (is.na(workers) || workers < 1L) stop("--workers must be a positive integer.", call. = FALSE)

if (!file.exists("DESCRIPTION") || !file.exists("reproduce.R")) {
  stop("Run reproduce.R from the repository root.", call. = FALSE)
}

# One thread per process for linear algebra libraries; parallelism comes from
# replicate-level workers.
Sys.setenv(OPENBLAS_NUM_THREADS = "1", OMP_NUM_THREADS = "1")
rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")

run <- function(script, ...) {
  arguments <- c(...)
  cat("+ Rscript", script, arguments, "\n")
  status <- system2(rscript, c(shQuote(script), arguments))
  if (!identical(status, 0L)) stop(script, " failed (exit status ", status, ").", call. = FALSE)
}

if (references) {
  run("scripts/01_reference_risks.R")
  run("scripts/validate_reference.R")
}
if (run_all) {
  run("scripts/check_resume.R")
  run("scripts/02_run_core.R", "500", workers)
  run("scripts/03_run_extensions.R", "200", workers)
  run("scripts/04_bootstrap_refit.R", "200", workers, "5000", "200")
  run("scripts/05_repair_bootstrap.R")
  run("scripts/04_bootstrap_refit.R", "1", min(workers, 2L), "50000", "500")
  run("scripts/06_baseline_bounds.R")
}
run("scripts/07_collect_results.R")
run("scripts/08_summarize.R", if (partial) "--partial")
run("scripts/check_summaries.R")
run("scripts/09_tables.R", if (partial) "--draft")
run("scripts/10_figures.R", if (partial) "--draft")
cat("Numerical summaries, tables and figures regenerated.\n")
