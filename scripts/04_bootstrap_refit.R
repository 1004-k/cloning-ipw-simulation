# Refitted subject bootstrap for the phase-specific model at gamma = 0.8.
# Usage: Rscript scripts/04_bootstrap_refit.R [outer=200] [workers=2] [n=5000] [R=200]
# The paper uses 200 outer cohorts with n = 5000 and R = 200, and one cohort per
# regime with n = 50000 and R = 500.
source("R/setup.R")
source("R/revision_analysis.R")
source("R/bootstrap.R")
load_logit_solver()
options(ccw.fast_logit = TRUE)

args <- script_args()
B <- arg_int(args, 1, 200)
workers <- arg_int(args, 2, 2)
n <- arg_int(args, 3, 5000)
R <- arg_int(args, 4, 200)
dir.create("results/bootstrap", showWarnings = FALSE)

grid <- CJ(outer = seq_len(B), regime = c("stable", "stress"))

run <- function(j) {
  z <- grid[j]
  path <- bootstrap_path(z$regime, n, z$outer, R)
  if (file.exists(path)) return(path)
  tryCatch({
    timing <- system.time(result <- run_bootstrap(z$regime, z$outer, n, R))
    result$elapsed <- timing[["elapsed"]]
    saveRDS(result, paste0(path, ".tmp"))
    file.rename(paste0(path, ".tmp"), path)
    if (file.exists(paste0(path, ".error"))) {
      file.rename(paste0(path, ".error"), paste0(path, ".initial_optimizer_error"))
    }
    cat(format(Sys.time()), path, timing[["elapsed"]], "seconds\n")
    path
  }, error = function(e) {
    writeLines(conditionMessage(e), paste0(path, ".error"))
    NA_character_
  })
}

expected <- grid[, bootstrap_path(regime, n, outer, R)]
pending <- which(!file.exists(expected))
paths <- parallel_map(pending, run, workers)
if (anyNA(unlist(paths))) stop("Bootstrap failures; inspect the .error files")

fwrite(rbindlist(lapply(expected, function(p) readRDS(p)$summary), fill = TRUE),
       sprintf("results/bootstrap_summary_n%d_B%d_R%d.csv", n, B, R))
