# Intervention-risk references for the baseline family, both grace-period
# regimes and the grace-period extensions (Supplementary Methods A).
# Usage: Rscript scripts/01_reference_risks.R [n=5000000]
source("R/setup.R")
source("R/reference_risks.R")

args <- script_args()
n <- if (length(args)) as.numeric(args[[1]]) else 5e6

if (file.exists("data/original_raw_smmr.csv")) {
  original_grid_performance()
  cat("Saved results/existing_performance.csv\n")
}

write_json_file(baseline_reference(n = n), "results/baseline_reference.json")
cat("Saved results/baseline_reference.json\n")

write_json_file(lapply(c("stable", "stress"), function(r) grace_reference(r, n = n)),
                "results/reference_risks.json")
cat("Saved results/reference_risks.json\n")

write_json_file(list(grace_reference("stable", n = n, G = 2L),
                     grace_reference("stable", n = n, G = 6L),
                     grace_reference("stable", n = n, complex_dgm = TRUE)),
                "results/extension_reference.json")
cat("Saved results/extension_reference.json\n")
