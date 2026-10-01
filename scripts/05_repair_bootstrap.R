# Re-run any n = 5000 bootstrap cohort that stopped with an optimizer error.
# The same seeds are used, and the earlier error message is kept for the record.
source("R/setup.R")
source("R/revision_analysis.R")
source("R/bootstrap.R")
load_logit_solver()
options(ccw.fast_logit = TRUE)

paths <- list.files("results/bootstrap", pattern = "n5000_.*_R200\\.rds\\.error$",
                    full.names = TRUE)
for (errorpath in paths) {
  path <- sub("\\.error$", "", errorpath)
  info <- regmatches(basename(path),
                     regexec("^(stable|stress)_n5000_outer([0-9]+)_R200.rds$", basename(path)))[[1]]
  if (length(info) != 3) stop("Unexpected error filename: ", basename(errorpath))
  if (file.exists(path)) {
    x <- readRDS(path)
    stopifnot(ncol(x$draws) == 200L, all(is.finite(x$draws)))
    file.rename(errorpath, paste0(path, ".initial_optimizer_error"))
    next
  }
  result <- run_bootstrap(info[2], as.integer(info[3]), 5000L, 200L)
  saveRDS(result, path)
  file.rename(errorpath, paste0(path, ".initial_optimizer_error"))
  cat(path, "reference optimizer fits:", result$summary$reference_optimizer_fits, "\n")
}
