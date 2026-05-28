# Codebook for precomputed CSV outputs

## Common scenario variables

- `family`: scenario family. `baseline` means strategies are distinguishable at time zero. `grace` means multiple strategies may initially be compatible.
- `grace_regime`: `not_applicable`, `stable`, or `stress`.
- `implementation`: implementation strategy. Main values are `direct_joint_ipw`, `cloned_redundant_ipw`, and `cloned_censoring_ipw`.
- `role`: plain-language role of the implementation.
- `gamma_switch`: strength of prognosis-driven post-baseline behaviour.
- `model_spec`: nuisance-model specification. Main values are `rich_aligned`, `omit_ltv`, `baseline_only`, and `minimal`.
- `n`, `K`, `G`: sample size, number of discrete intervals, and grace-period deadline.

## Effect measures and operating characteristics

- `risk_0`, `risk_1`: estimated fixed-time risks under strategy 0 and strategy 1.
- `rd`: estimated risk difference, strategy 1 minus strategy 0.
- `rr`: estimated risk ratio.
- `log_rr`: log risk ratio.
- `se_rd`, `se_log_rr`: standard errors for the risk difference and log risk ratio.
- `truth_risk_0`, `truth_risk_1`, `truth_rd`, `truth_rr`, `truth_log_rr`: Monte Carlo truth values.
- `bias_rd`: mean estimated risk difference minus truth.
- `rmse_rd`: root mean squared error for the risk difference.
- `coverage_rd`: empirical coverage for the risk difference.
- `bias_log_rr`, `rmse_log_rr`, `coverage_log_rr`: corresponding log risk-ratio summaries.

## Weight diagnostics

- `ess` or `median_ess`: Kish effective sample size computed on weighted analysis rows.
- `p99_weight` or `median_p99_weight`: 99th percentile of analysis weights.
- `max_weight` or `median_max_weight`: maximum analysis weight.

## Equivalence-check file

`equivalence_check_baseline.csv` compares direct IPW with redundant cloned IPW in baseline-distinguishable scenarios. Differences should be near numerical zero if the redundant cloned implementation is only duplicating an already separated contrast.
