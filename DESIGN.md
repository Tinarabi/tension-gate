# Sampling design protocol

Written after reproducing the stored fits and before running any new design. The four stored scans, their seeds and their outputs stay as they are.

## Question

You have 540 open-or-closed observations and only a rough idea where the channel opens. Which tensions should you use, and how often does the plan leave you with no estimate at all?

## Quantities

| Quantity | Unit | Meaning |
|---|---|---|
| tension x | mN/m | assumed calibrated |
| area A | nm² | slope of the log odds times kBT, 8.284 in the generator |
| midpoint | mN/m | 10 + offset. The offset is drawn uniformly from −2 to 2 for each run and is never given to a design |
| interval | nm² | 95% profile likelihood interval from the existing `fit` |
| failure | share of all runs | no finite positive estimate: saturated, separated, or flat or reversed |
| one-sided | share of all runs | a fit exists but the lower end of the interval is zero |

**Conditional** numbers use only runs with a fit. **Unconditional** numbers use every run. A failure then counts as a miss for coverage and as an infinitely wide interval for precision. Unconditional precision is reported as quantiles, because the mean would be infinite.

## Designs

Every design uses exactly 540 observations and expects the midpoint at 10 mN/m.

- The four stored scans, unchanged: `span` 7.5–12.5, `below` 6–8.3, `above` 11.7–14, `narrow` 9.92–10.08. Nine tensions, 60 observations each.
- `broad`: nine tensions, 60 each, centred at 10. Half range chosen on tuning seeds from 2, 2.5, 3, 4 and 5 mN/m.
- `two-stage`: a pilot on nine tensions from 6 to 14, then nine tensions placed by the pilot counts alone. Pilot size 90, 180 or 270 and second-stage half range 2, 3 or 4 units of fitted log odds are chosen on tuning seeds. The final fit pools both stages. If the pilot is separated, the second stage is centred in the gap with a half range of 1.5 mN/m. If it is all closed or all open, it is centred on the upper or lower pilot edge with 2 mN/m. If it is flat or reversed, the pilot range is repeated. Centres stay within the pilot range and half ranges between 0.5 and 4 mN/m.
- `oracle`: the chosen second-stage rule applied to the true curve, all 540 observations. Nobody can run this. It is the positive control.
- `wrong pilot`: two-stage, but the second stage is placed by the pilot of another run with another midpoint. This is the negative control for the pilot carrying information.

Both `broad` and `two-stage` are tuned by the same criterion, so the comparison is not a tuned plan against an untuned one.

## Seeds

Tuning 10000–10299. Evaluation 20000–21999. Stress cases 30000–30999. Misfit 40000–40999. Page grid 50000–50299. Attacks outside the main run start at 90000. The stored study used 0–300. Each run seeds one generator with [seed, design number]. Offsets come from [seed, 99], so all designs meet the same midpoints.

## Main contrast

The 90th percentile of unconditional width: nine in ten runs do at least this well. `two-stage` minus `broad`, with a 95% bootstrap interval over whole runs (2000 resamples). Tuning uses the same number.

**What would refute the idea that a pilot helps.** The interval includes zero or favours `broad`, or `two-stage` fails more often than `broad`, or `wrong pilot` does as well as `two-stage`.

Rates get exact 95% binomial intervals. These cover simulation noise only, not a wrong model.

## Checks and tolerances

- An independent Newton fit in centred tension, with its own likelihood, must match area to 10⁻⁶ relative. Both solvers stop far below this, and the narrowest interval is about 10⁵ times wider.
- At each interval end the loss, minimized again over the intercept by a different routine, must exceed the best loss by 1.92073 within 10⁻⁵.
- A linear program decides separately whether each separated sample has a finite maximum.
- A channel with zero area must yield an interval that excludes zero in about 2.5% of runs. More than 4% in 1000 runs would be a fault (the binomial standard error is 0.5 points).
- The correlation of area with zero-tension energy must be positive in the parameterization of the figure, both from the curvature and across repeated fits.

## Wrong model

Three states with weights 1, exp(0.5x − 4.5) and exp(2x − 20), shifted by the offset. Two observation rules: *any current counts as open*, or *only the full current counts as open*. The two-state fit is then a projection. Its target is computed by minimizing expected loss at the tensions actually used. Report coverage of the full area and of that target separately, and the share of runs flagged by a deviance test at 5%. If the target were the same for every design, the fitted area could be called a property of the channel in this case.

## Stress cases

Same frozen designs, no retuning: offsets up to ±0.5 and ±4 mN/m, areas of half and twice the assumed value, and a midpoint that moves 0.5 mN/m between the two stages.

## Deviations

- **The zero-area check was enlarged.** With 1000 runs the two-stage plan claimed a positive area in 3.9% of runs, inside the 4% limit, but its interval (2.8 to 5.3%) left out 2.5%. An attack on 10000 new runs (seeds 90000–99999) gave 3.8% for two-stage and 2.6% for broad. The stored check now uses 10000 runs on seeds 60000–69999. The excess is real and is reported as a cost of letting the pilot choose the range.
- **Correlated records were added.** The protocol assumed independent records throughout. A stress case now gives records at one tension a shared fluctuation (beta-binomial, correlation 0.02 and 0.1).
- The tuned pilot size (90) and second-stage range (4 log-odds units) are both at the edge of the tuning grid. They were kept. A better pair may lie outside it.
- The test of an unknown observation rule showed that the rule was checked too late. It is now rejected at once. No result changed.
- **A disagreement example was added after seeing the misfit table.** The channel with the partial state is scanned twice, at 6.5–9.5 and 9.5–12.5 mN/m, 540 observations each. The scans were picked because their expected fits differ, so the example shows that a conflict can happen, not how common it is. Its frequency for this one pair comes from seeds 45000–45999, with the correct model as the control.
- **Wording was limited after an independent check.** No number changed. The text now says how runs without an estimate are scored, that the size of the gain belongs to the tuned case, and that the misleading pilot shows harm but not where the gain comes from.

# Records in correlated batches: protocol

A public summary of the protocol fixed before the evaluation runs of `batches.py`.

**Question.** Does a 95% interval for the area still contain the true value in 95% of runs when records come in batches that fluctuate together?

**Unit.** A record is one open-or-closed observation. Records of one batch share one draw of the open probability, Beta with mean p and intraclass correlation rho. Batches are independent. Every run has 540 records, 90 of them in the pilot of the two-stage plan.

**Settings.** Plans `broad`, `two-stage` and `narrow`. Correlation 0, 0.02 and 0.1. Batches of 5, batches of 10, or one batch per tension and stage. 2000 runs per setting on seeds from 200000, controls on seeds from 210000 and 220000.

**Analyses.** Independent records, as before. Beta-binomial profile likelihood with the true correlation, as a reference. The independent likelihood ratio divided by 1 + (m − 1) rho-hat, with rho-hat from batches at the same tension, using either an F cutoff or a cutoff from 199 repeats of the whole plan. With one batch per tension, rho is not estimable from repeats. A fourth analysis takes it from the scatter about the fitted curve and assumes that curve.

**Decision, in this order.** Wrong model, not estimable, more than 5% of runs without an interval, then coverage: the exact 95% interval of the covered share must contain 95% and the share must be at least 93%. Width is compared only where both plans pass. A run without an interval is a miss and is infinitely wide.

**Controls.** Another run's pilot, a midpoint that moves between stages, a partly open state, zero, half and twice the area, the second stage held fixed in the repeats, and one batch falsely labelled as several.

**Assumed.** Batch membership is known. A pass holds for the stated area and midpoint range.

**Not covered.** Correlation in time within a channel, unequal correlation across tensions and tension error.
