# Main grid: B replicates x two grace-period regimes x three switching
# coefficients, fitting the pooled rich, phase-specific and oracle models.
# Usage: Rscript scripts/02_run_core.R [B=500] [workers=4] [first=1]
source("R/setup.R")
source("R/revision_analysis.R")
load_logit_solver()
options(ccw.fast_logit = TRUE)

args <- script_args()
B <- arg_int(args, 1, 500)
workers <- arg_int(args, 2, 4)
first <- arg_int(args, 3, 1)
dir.create("results/core", showWarnings = FALSE)

grid <- CJ(replicate = seq.int(first, B), grace_regime = c("stable", "stress"),
           gamma_switch = c(0, .4, .8))
core_path <- function(regime, gamma, replicate) {
  sprintf("results/core/%s_gamma%02d_rep%03d.rds", regime, round(10 * gamma), replicate)
}

run <- function(j) {
  z <- grid[j]
  filename <- core_path(z$grace_regime, z$gamma_switch, z$replicate)
  if (file.exists(filename)) return(filename)
  tryCatch({
    out <- run_revision_rep(z$grace_regime, z$gamma_switch, z$replicate, sensitivity = TRUE)
    saveRDS(out, paste0(filename, ".tmp"))
    file.rename(paste0(filename, ".tmp"), filename)
    cat(format(Sys.time()), filename, "complete\n")
    filename
  }, error = function(e) {
    writeLines(conditionMessage(e), paste0(filename, ".error"))
    cat(filename, "ERROR", conditionMessage(e), "\n")
    NA_character_
  })
}

expected <- grid[, core_path(grace_regime, gamma_switch, replicate)]
pending <- which(!file.exists(expected))
result <- parallel_map(pending, run, workers)
if (anyNA(unlist(result))) stop("At least one replicate failed; inspect the .error files")

out <- lapply(expected, readRDS)
for (name in c("estimates", "clipping", "risksets")) {
  fwrite(rbindlist(lapply(out, `[[`, name)),
         sprintf("results/core_%d_%d_%s.csv", first, B, name))
}
writeLines(capture.output(sessionInfo()), "results/sessionInfo.txt")
