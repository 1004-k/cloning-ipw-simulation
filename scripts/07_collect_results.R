# Combine per-replicate RDS files into the CSV files used by the summaries.
# Missing folders are skipped, so saved CSV files can be used directly.
source("R/setup.R")

for (kind in c("core", "extensions")) {
  paths <- list.files(file.path("results", kind), pattern = "\\.rds$", full.names = TRUE)
  if (!length(paths)) next
  objects <- lapply(paths, readRDS)
  for (name in c("estimates", "clipping", "risksets")) {
    fwrite(rbindlist(lapply(objects, `[[`, name)),
           paste0("results/", kind, "_current_", name, ".csv"))
  }
  cat(kind, length(paths), "completed datasets\n")
}

paths <- list.files("results/bootstrap", pattern = "_R200\\.rds$", full.names = TRUE)
if (length(paths)) {
  fwrite(rbindlist(lapply(paths, function(p) readRDS(p)$summary), fill = TRUE),
         "results/bootstrap_current.csv")
}
