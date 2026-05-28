# Decision taxonomy: when does cloning matter?

| Setting | Are strategies distinguishable at time zero? | Recommended implementation | Main warning |
|---|---:|---|---|
| Treatment A versus B assigned or initiated at time zero | Yes | Direct joint treatment-and-censoring IPW | Cloning is usually redundant and should not be presented as a superior estimator. |
| Sustained use after observed initiation | Usually yes | Direct artificial-censoring IPW, with treatment weighting if treatment is observational | Cloning does not solve confounding, positivity, or model misspecification. |
| Grace-period initiation where multiple strategies remain compatible at time zero | No | Cloned-data artificial-censoring IPW | Cloning represents multiple initial compatibility; it does not fix nuisance-model failures. |
| Confirmation/refill within a prespecified window | Often no if eligibility precedes confirmation | Specify as a sustained strategy from initiation; use direct or cloned-data IPW depending on compatibility structure | Do not shift time zero to confirmation unless the estimand is explicitly among early persisters. |
| Repeated eligibility over calendar time | Not a single-baseline problem | Sequential target-trial emulation, possibly with cloning within each trial | Do not confuse repeated trials with a simple clone-censor-weight analysis. |

The table deliberately distinguishes design representation from statistical adjustment. Choosing cloned-data IPW does not remove the need to model treatment assignment, artificial censoring, measured time-varying confounding, and positivity.
