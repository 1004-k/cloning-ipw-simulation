# Shared setup sourced by every script. Scripts are run from the repository
# root, for example: Rscript scripts/08_summarize.R

if (!file.exists("DESCRIPTION") || !dir.exists("R") || !dir.exists("scripts")) {
  stop("Run scripts from the repository root (the folder containing DESCRIPTION).",
       call. = FALSE)
}

# Table headers and figure labels contain Unicode characters (for example the
# Greek gamma), which require a UTF-8 character locale.
if (!isTRUE(l10n_info()[["UTF-8"]])) {
  for (utf8_locale in c("C.UTF-8", "C.utf8", "en_US.UTF-8")) {
    if (nzchar(suppressWarnings(Sys.setlocale("LC_CTYPE", utf8_locale)))) break
  }
  rm(utf8_locale)
}

suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
source("R/logit_solver.R")

# Two-sided 95% normal quantile used for all Wald intervals.
Z95 <- qnorm(0.975)

dir.create("results", showWarnings = FALSE)

script_args <- function() commandArgs(trailingOnly = TRUE)

arg_int <- function(args, i, default) {
  if (length(args) >= i) as.integer(args[[i]]) else as.integer(default)
}

# Replicate-level tasks set their own seeds, so results do not depend on the
# number of workers. Forked workers are not available on Windows.
parallel_map <- function(X, FUN, workers = 1L) {
  workers <- max(1L, as.integer(workers))
  if (workers > 1L && .Platform$OS.type == "windows") {
    message("Forked parallel workers are unavailable on Windows; running sequentially.")
    workers <- 1L
  }
  if (workers == 1L) return(lapply(X, FUN))
  parallel::mclapply(X, FUN, mc.cores = workers, mc.preschedule = FALSE,
                     mc.set.seed = FALSE)
}

read_json_file <- function(path) {
  jsonlite::fromJSON(path, simplifyVector = FALSE)
}

write_json_file <- function(x, path) {
  jsonlite::write_json(x, path, auto_unbox = TRUE, digits = NA, pretty = TRUE)
}

require_files <- function(paths) {
  missing <- paths[!file.exists(paths)]
  if (length(missing)) {
    stop("Required input file(s) not found:\n  ", paste(missing, collapse = "\n  "),
         call. = FALSE)
  }
  invisible(TRUE)
}

# Proportion of TRUE values, counting missing comparisons as FALSE.
prop_true <- function(x) {
  x[is.na(x)] <- FALSE
  mean(x)
}
