# Validate saved replicate files before resuming. An incomplete write is set
# aside and regenerated with its original seed; it is never treated as a
# failed replicate.
source("R/setup.R")

for (kind in c("core", "extensions", "bootstrap")) {
  paths <- list.files(file.path("results", kind), pattern = "\\.rds$", full.names = TRUE)
  bad <- 0L
  for (path in paths) {
    ok <- tryCatch({
      x <- readRDS(path)
      if (kind == "bootstrap") {
        stopifnot(all(is.finite(x$draws)), ncol(x$draws) == x$summary$R)
      } else {
        stopifnot(all(is.finite(x$estimates$rd)), nrow(x$estimates) > 0)
      }
      TRUE
    }, error = function(e) FALSE)
    if (!ok) {
      file.rename(path, paste0(path, ".torn_write"))
      bad <- bad + 1L
    }
  }
  cat(kind, length(paths), "files checked;", bad, "incomplete files set aside\n")
}
