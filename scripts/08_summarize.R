# Performance summaries from the saved replicate-level estimates.
# No cohort is generated and no model is fitted.
# Usage: Rscript scripts/08_summarize.R [--partial]
#   --partial  summarize an incomplete grid (for checking work in progress);
#              tables and figures built from it are marked as drafts.
source("R/setup.R")
source("R/summaries.R")

partial <- "--partial" %in% script_args()
summarize_revision(partial = partial)
publication_summaries()
