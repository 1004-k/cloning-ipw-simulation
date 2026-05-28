# Methodological notes

## Rich aligned nuisance model

The `rich_aligned` model includes measured baseline covariates, time-varying prognosis, and, in grace-period clones, pre-decision compatibility history. It is not an oracle model for the full data-generating mechanism.

## Design representation versus nuisance adjustment

Cloning represents multiple strategy compatibility at time zero. It does not by itself solve confounding, positivity violations, artificial-censoring model misspecification, or weight instability. These features are evaluated separately by varying nuisance-model specifications and grace-period regimes.

## Primary and stress grace-period regimes

The `stable` grace regime is the primary grace-period setting. The `stress` regime is a secondary positivity-stress analysis designed to show how cloned-data weighting behaves when artificial-censoring weights become less stable.

## Fixed-time risks

The primary fixed-time risk estimator uses a saturated strategy-by-interval pooled-logit model. This avoids relying on a proportional discrete-time hazard assumption for the primary risk difference and risk ratio.

## Uncertainty

The main Monte Carlo grid uses robust or clustered standard errors for computational feasibility. These standard errors do not fully propagate uncertainty from nuisance-weight estimation. The optional bootstrap script re-estimates nuisance weights within bootstrap samples for representative scenarios.

## Monte Carlo truth

The target parameters are Monte Carlo truths under the simulated strategies. The full run defaults to `n_truth = 1,000,000`.

## Grace-period treatment coding

The grace-period family uses a common pre-initiation state. Strategy 0 is the reference active strategy after initiation and strategy 1 is the contrast strategy. The treatment effect parameter is relative for strategy 1 versus strategy 0.

## Event-row censoring weights

For baseline-distinguishable strategies, the outcome is generated during interval `t` and deviation is generated at the end of that interval. Event rows are not used to fit the end-of-interval deviation model because they are not at risk for a later deviation in the same interval. Event rows still receive the censoring weight accumulated through the start of the event interval.
