# Formatted main and supplementary tables from the saved summaries.
# Usage: Rscript scripts/09_tables.R [--draft]
# Writes one UTF-8 CSV per table to output/tables/ and, when the officer and
# flextable packages are installed, all tables to output/tables/tables.docx.
# Summaries of an incomplete grid (08_summarize.R --partial) require --draft
# and are written to output/tables_draft/ instead.
source("R/setup.R")
source("R/tables.R")

draft <- "--draft" %in% script_args()
require_files("results/validation_summary.json")
partial <- isTRUE(read_json_file("results/validation_summary.json")$partial)
if (partial && !draft) {
  stop("The summaries are from an incomplete grid; rerun with --draft.", call. = FALSE)
}
out_dir <- if (draft) "output/tables_draft" else "output/tables"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

tables <- build_tables()
for (name in names(tables)) {
  fwrite(tables[[name]], file.path(out_dir, paste0(name, ".csv")), bom = TRUE)
}
cat("Saved", length(tables), "tables to", out_dir, ":", paste(names(tables), collapse = ", "), "\n")
skipped <- setdiff(names(TABLE_TITLES), names(tables))
if (length(skipped)) cat("Inputs not found for:", paste(skipped, collapse = ", "), "\n")

if (requireNamespace("officer", quietly = TRUE) && requireNamespace("flextable", quietly = TRUE)) {
  write_tables_docx(tables, file.path(out_dir, "tables.docx"), draft = draft)
  cat("Saved", file.path(out_dir, "tables.docx"), "\n")
} else {
  cat("Install officer and flextable to also write tables.docx\n")
}
