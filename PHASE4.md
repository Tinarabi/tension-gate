# Test of the accepted interval on new kinds of correlation

Written before the test conditions were opened.

## Question

The accepted interval (independent-record fit, correlation estimated from the batches, whole plan replayed) was tested on batches whose open probability is beta-distributed. Records in a real trace can instead be correlated in time. Does the interval still hold the true area then, and which recommendation survives which kind of dependence?

## What is fixed

- `gate.py`, `designs.py` and `batches.py` are unchanged: the two-state fit, the two plans (broad 7–13 mN/m; pilot of 90 records, then 450), 199 replays, 540 records per run.
- `phase4.py` assembles the runs and calls `batches.analyse`. A generator module, `formulas.py`, is written after the conditions are opened. It only turns the given formulas into open counts per batch.
- The conditions, their parameters and the seeds were chosen by someone who did not write the analysis. They are copied to `dependence/settings.json` unchanged.
- For each condition the generator is also run 4000 times at open probability one half, to measure the correlation of two records in one batch (`within`) and in two batches at one tension (`between`). The reference analysis is given `within`; below 0.001 it is given zero.

## Number of independent runs

The sealed file supplies its own seeds. Before it was opened we were told there are 64, too few to judge coverage: 64 runs resolve 95% only to about 5 points either way. Each supplied seed s therefore gives K runs, k = 0 … K−1, with run seed `SeedSequence([s, k])` (first 64-bit word), K the smallest integer that gives at least 2000 runs per condition and plan. With 64 seeds, K = 32 and 2048 runs. The exact 95% binomial interval of an observed 95.0% is then about 94.0 to 95.9%. Every run has its own midpoint and its own record streams, so the run is the independent unit. The two plans share the run seed and with it the midpoint.

## Decision rule, as before

Every run stays in the denominator. An analysis passes in a condition when at most 5% of runs have no interval, the exact 95% binomial interval of its coverage contains 0.95 and coverage is at least 93%. Widths of the two plans are compared only where both pass, by the difference of the widths reached by 9 in 10 runs with a bootstrap over whole runs. A run whose records per tension do not divide into batches has no interval.

The decision table lists, for every condition and plan, each analysis that passes, with the dependence assumptions it needs and whether the condition meets them. The reference analysis is never recommended: no experiment knows the correlation.

## Predictions

Each applies to every condition that meets its description. A condition that meets none is reported without a prediction.

1. Where (m − 1) × within ≥ 0.15 for batches of m records, the independent-record interval covers too little with both plans.
2. Where between < 0.002, the two-state curve is right, m ≥ 5 and divides the records, and (m − 1) × within ≤ 1.9, the replayed interval covers at least 93% with both plans and its coverage is not significantly below 95%.
3. Where between ≥ 0.01, the replayed interval covers too little, or has no interval in more than 5% of runs, with at least one plan.
4. Where the replayed interval passes with both plans, the two-stage width reached by 9 in 10 runs is the smaller one, with a bootstrap interval below zero.

A prediction fails if one condition that meets its description contradicts it.

## Development runs

400 runs per condition and plan, seeds 310000–310399, batches of 10, records from a stationary two-state Markov channel (`phase4.py --pilot`). These shaped the predictions. They are not evidence for them.

| Records | within | between | Independent, broad / two-stage | Replayed, broad / two-stage |
|---|---:|---:|---:|---:|
| independent | −0.001 | 0.000 | 94.8 / 94.5% | 95.8 / 94.8% |
| Markov, weak | 0.022 | 0.000 | 93.8 / 95.3% | 96.0 / 96.3% |
| Markov, middle | 0.116 | 0.000 | 83.5 / 88.3% | 96.3 / 97.8% |
| Markov, strong | 0.339 | 0.001 | 71.8 / 66.8% | 95.5 / 94.5% |
| one long trace per tension, cut into batches | 0.70 | 0.18 | 32.5 / 40.3% | 66.5 / 82.5% |

## Limits set in advance

The test conditions are simulations. One correlation estimate is shared by all tensions. The area is the slope of the fitted two-state curve, not a molecular size.

## Changes after the freeze

25 December 2026, after the conditions were read and before any of them was run. The measurement of `within` and `between` used a probability fixed at one half, whatever the tension. A condition that moves the midpoint would then measure no correlation at all. It now uses the two-state curve at its midpoint, 10 mN/m, which is one half there and follows a moving midpoint. The other conditions are not affected. No limit, prediction or analysis changed.

The change decides which predictions apply to C7. With the measurement as frozen, C7 is by construction a set of independent records at probability one half: it would have shown no correlation, prediction 3 would have had no condition to test it, and C7 would have met the two numeric limits of prediction 2, kept out only by its requirement that the two-state curve be right. No coverage, pass verdict or width comparison depends on the change, because, among the analyses, only the reference analysis uses the measured value, and it was not run. The value also fills the correlation column and decides the assumption-met column of the decision table.

After the change and before the full run, every condition was run once with 20 runs to check that the code ran. Its coverage counts were visible. Nothing was changed after it.

The conditions ask for the independent-record and the replayed analysis only, so the estimated and the reference analysis were not run.
