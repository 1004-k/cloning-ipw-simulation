# ============================================================
# 08_session_info.R
# Save session information for reproducibility.
# ============================================================

save_session_info <- function(out_dir = "output_pilot") {
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  sink(file.path(out_dir, "sessionInfo.txt"))
  print(sessionInfo())
  sink()
  invisible(TRUE)
}
