# Simulation data dictionary

## Common variables

| Variable | Meaning |
|---|---|
| `id` | Original individual identifier. |
| `t` | Discrete follow-up interval. |
| `family` | Target-trial family: `baseline` or `grace`. |
| `implementation` | Analysis implementation: `direct_joint_ipw`, `cloned_redundant_ipw`, `cloned_censoring_ipw`, or optional `landmark_classified_negative_control`. |
| `role` | Manuscript interpretation role of the implementation. |
| `x1`, `x2`, `x3` | Baseline covariates. |
| `l0` | Baseline prognostic state. |
| `l_t` | Time-varying prognostic state at interval `t`. |
| `current_a` | Current treatment during interval `t`. In code, 1 corresponds to strategy/treatment 1 and 0 corresponds to strategy/treatment 0. |
| `event` | Outcome indicator during interval `t`. |
| `at_risk` | Indicator for being at risk at interval start. |
| `analysis_strategy` | Strategy used in the analysis model. |
| `weight` | Final analysis weight. |

## Baseline-distinguishable family

| Variable | Meaning |
|---|---|
| `a0` | Baseline initiated treatment. |
| `true_p_a0` | True probability of initiating treatment 1 under the DGM. |
| `deviation` | Artificial-censoring event due to switching or discontinuation. |
| `sw_treat` | Stabilised treatment weight. |
| `sw_cens` | Stabilised artificial-censoring weight. |
| `clone_id` | Present only in the redundant cloned implementation. Incompatible clones are removed at time zero. |

## Grace-period family

| Variable | Meaning |
|---|---|
| `start_now` | Observed initiation during the interval. |
| `observed_new_drug` | Drug initiated if `start_now = 1`. |
| `observed_action` | Observed post-baseline action: start, switch, stop, or none. |
| `required_start_now` | Deterministic protocol trigger for the dynamic strategy. |
| `clone_id` | Clone identifier combining individual and assigned strategy. |
| `compatible_start` | Clone-specific indicator that observed start matches assigned strategy. |
| `wrong_start` | Clone-specific indicator that observed start is incompatible with assigned strategy. |
| `deviation` | Clone-specific incompatibility/artificial-censoring event. |

## Output files

| File | Meaning |
|---|---|
| `truth_smmr.csv` | Large Monte Carlo approximation of fixed-time risks under target strategies. |
| `raw_smmr.csv` | Replicate-level estimates. |
| `perf_smmr.csv` | Operating-characteristics summary. |
| `equivalence_check_baseline.csv` | Direct versus redundant-clone differences in the baseline-distinguishable family. |
