# Focused extensions: grace lengths G = 2 and 6, severe support and the
# combined complex mechanism, each with B replicates at gamma = 0.8.
# Usage: Rscript scripts/03_run_extensions.R [B=200] [workers=2]
source("R/setup.R")
source("R/revision_analysis.R")
source("R/extensions.R")
load_logit_solver()
options(ccw.fast_logit = TRUE)

args <- script_args()
B <- arg_int(args, 1, 200)
workers <- arg_int(args, 2, 2)
dir.create("results/extensions", showWarnings = FALSE)

scenarios <- data.table(scenario = c("standard", "standard", "severe_support", "complex"),
                        G = c(2L, 6L, 4L, 4L))
grid <- scenarios[, .(replicate = seq_len(B)), by = .(scenario, G)]
setorder(grid, replicate, scenario, G)
extension_path <- function(scenario, G, replicate) {
  sprintf("results/extensions/%s_G%d_rep%03d.rds", scenario, G, replicate)
}

run <- function(j) {
  z <- grid[j]
  path <- extension_path(z$scenario, z$G, z$replicate)
  if (file.exists(path)) return(path)
  tryCatch({
    x <- run_extension(z$scenario, z$G, z$replicate)
    saveRDS(x, paste0(path, ".tmp"))
    file.rename(paste0(path, ".tmp"), path)
    cat(format(Sys.time()), path, "complete\n")
    path
  }, error = function(e) {
    writeLines(conditionMessage(e), paste0(path, ".error"))
    NA_character_
  })
}

expected <- grid[, extension_path(scenario, G, replicate)]
pending <- which(!file.exists(expected))
paths <- parallel_map(pending, run, workers)
if (anyNA(unlist(paths))) stop("Extension failures; inspect the .error files")

out <- lapply(expected, readRDS)
for (name in c("estimates", "clipping", "risksets")) {
  fwrite(rbindlist(lapply(out, `[[`, name)), paste0("results/extension_", name, ".csv"))
}
