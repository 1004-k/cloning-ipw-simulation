# Simulation design

## Primary aim

The simulation evaluates when direct artificial-censoring inverse-probability weighting is sufficient and when cloned-data inverse-probability weighting is required for sustained-treatment strategies. The key distinction is whether the strategies are already distinguishable at time zero or whether a person may initially remain compatible with multiple strategies.

## Core estimands

Primary estimands at the fixed end of follow-up:

- risk under strategy 0;
- risk under strategy 1;
- risk difference;
- risk ratio.

Secondary estimand:

- hazard ratio, reported only as a familiar but less interpretable summary.

## Scenario family 1: baseline-distinguishable strategies

Example: compare individuals who initiate Drug A versus Drug B at time zero.

Implementation:

- `direct_joint_ipw`: treatment weighting for baseline treatment assignment plus censoring weighting for protocol deviation.

Equivalence check:

- `cloned_redundant_ipw`: clone each person into both strategies, censor the incompatible clone at time zero, then use the same joint weights. This checks whether cloning adds information when the strategies are already distinguishable at time zero.

## Scenario family 2: grace-period or non-distinguishable strategies

Example: individuals are eligible at time zero and may remain compatible with multiple strategies during a grace period.

Implementation:

- `cloned_censoring_ipw`: clone each person into strategy 0 and strategy 1; censor each clone when the observed treatment history becomes incompatible with that clone's assigned strategy; weight the remaining compatible clone-periods.

Optional negative control, off by default:

- `landmark_classified_negative_control`: classify individuals by the treatment they happened to start by the end of the grace period and start follow-up after the grace period. This changes the target population and ignores events before the landmark, so it is retained only as a didactic contrast.

## Time-varying prognosis

Both scenario families include a time-varying prognostic state `l_t` that is affected by prior treatment and predicts future protocol deviation and outcome.

## Model specification grid

- `rich_aligned`: includes baseline covariates and time-varying prognosis.
- `omit_ltv`: omits time-varying prognosis.
- `baseline_only`: uses baseline covariates only.
- `minimal`: includes time and strategy only.

## Performance measures

Primary:

- bias of risk difference;
- RMSE of risk difference;
- coverage of risk difference;
- bias and RMSE of log risk ratio;
- coverage of log risk ratio.

Diagnostics:

- effective sample size;
- 99th percentile of weights;
- maximum weight;
- number of analysis rows and number of original individuals.

Secondary:

- hazard ratio and its standard error from a weighted Cox model.
