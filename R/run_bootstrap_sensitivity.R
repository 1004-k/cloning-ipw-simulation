# Optional bootstrap sensitivity run.
# Use after quick/pilot checks pass.
source("R/09_bootstrap_sensitivity.R")
res_boot <- run_example_bootstrap_sensitivity(R = 100L)
print(res_boot)
