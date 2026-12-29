# Can a narrow interval be confidently wrong?

A tension-gated channel recorded 540 times, and what happens to its 95% interval when records remember each other. A simulated study.

## Summary

![Drawing of the whole study: a pulled channel, records in batches, a narrow and a wide interval against the true value, then what held, what failed and what stays open](figures/01-story.svg)

*Figure 1. The whole story. Above, the scene and the trap. Below, what held, what failed and what stays open. The two intervals at the top show the idea and are not data.*

A simulated channel is recorded 540 times as open or closed. A curve fit turns the records into an effective area with a 95% interval. The interval promises to contain the true area in 95 of 100 such experiments.

The promise breaks when records that were taken together agree with each other and the analysis counts each as new. Among the conditions with independent batches, the lowest coverage for this analysis was 77.7% with fast and slow memory on the two-stage plan.

An analysis that is told which records share a batch estimates their memory and adjusts the width. With independent batches it contained the true area in 94.6 to 97.0% of runs. Of the twelve cells with independent batches, a cell being one condition with one sampling plan, eight pass the rule fixed in advance and four are too wide by it.

Both analyses failed in the one condition where the batches are linked, a midpoint that wanders from batch to batch. That condition also flattens the average curve, so the test does not show what linked batches would do on their own.

Every number here is simulated. No channel was recorded.

## A scene and a trap

Picture a patch of membrane with one channel in it. The channel is either closed or open. Pulling on the membrane makes opening more likely. Somebody records 540 times whether it is open, at several strengths of pull, and fits a curve. The slope of the curve gives the area by which the channel grows when it opens.

The interval around that area looks narrow and precise. The trap is the number 540. It sounds like a lot of evidence, and it would be if every record were new. Records taken in quick succession from one channel need not be new. A channel that was open a moment ago may well still be open.

![Drawing: ten different faces, ten photos of one face, and ten records of one batch](figures/02-idea.svg)

*Figure 2. The idea. Ten different people are ten pieces of news. Ten photos of one face are close to one. A batch of ten records at strong memory lies between, worth about 4.4 independent records near the tension where the channel is half open.*

## The channel and the two plans

The channel has two states. At tension $\sigma$ the probability that a record says open is

$$
p(\sigma)=\frac{1}{1+\exp[-(\sigma-\sigma_{1/2})\,\Delta A/k_BT]} .
$$

Here $\Delta A$ = 8.284 nm² is the change of area between closed and open, $k_BT$ is the thermal energy at 300 K, and $\sigma_{1/2}$ is the midpoint, the tension at which the channel is open half of the time. Tension is in mN/m. In words: the odds of being open grow by the same factor for each step of tension, and a larger area makes that factor larger.

In each run the midpoint is drawn between 8 and 12 mN/m. No plan is told where it lies. Sukharev and co-workers measured the open probability of the channel MscL against membrane tension and fitted a two-state model, obtaining an area of 6.5 nm² [1]. The area used here is a teaching choice and is not theirs.

![Drawing: the open probability against tension, the broad scan with nine tensions, and the two-stage plan with a pilot and a second stage](figures/03-plans.svg)

*Figure 3. Two ways to spend the same 540 records. Both use nine tensions per stage. The positions of the second stage are one example, because the pilot chooses them.*

The broad scan spends 60 records at each of nine tensions from 7 to 13 mN/m. The two-stage plan first spends 90 records on a pilot from 6 to 14 mN/m. It then places the other 450 around the tension where the pilot says the curve rises. Both plans were chosen in an earlier comparison, on independent records, and kept unchanged.

Records are taken in batches, a group of records made together at one tension. A batch has 10 records, except in one condition where it has 5.

![Left, the open share of every batch of one two-stage run against tension with the fitted and true curves. Right, the independent interval and the batch-aware interval against the true area](figures/04-one-run.svg)

*Figure 4. One simulated run with fast and slow memory. It was picked as the first stored run in which the independent interval misses the true area and the batch-aware interval holds it. Dots are batches, spread sideways where several share a value. Both intervals belong to the same fitted area. Data: `04-one-run.csv` and `04-one-run-intervals.csv`.*

## What memory does to records

Take a batch of $m$ records at one tension. Let $\rho$ be the correlation of two of them, a number that is 0 for independent records and 1 for identical ones. The number of open records then has the variance

$$
m\,p(1-p)\,[1+(m-1)\rho],
$$

the form used for clustered yes-or-no data [2]. Here $p$ is the probability of open. The first factor is the variance of $m$ coin tosses. The bracket is the variance factor: how much further a batch count strays than tosses would. With $m$ = 10 and $\rho$ = 0.139 the factor is 2.25, and ten records carry about as much information about $p$ at one half as 4.4 independent ones.

The seven test conditions make memory in different ways. C1 has none. C2 and C3 are Markov chains, where each record leans toward the one before. C4 and C6 cut a hidden Gaussian signal at a threshold, with one time scale and with two. C5 alternates, so neighbours tend to differ. C7 lets the midpoint drift and is described later.

![Rows of filled and empty boxes for six conditions, grouped into batches](figures/05-records.svg)

*Figure 5. What the memory looks like. 60 records per condition at open probability one half, drawn with the generators' own functions for this report. They illustrate the conditions and are not runs of the test.*

The strength of the memory need not be the same at every tension. For the hidden Gaussian signal it is strongest where the channel is half open and weaker where it is mostly open or mostly closed. The study measures the correlation at one half. The batch-aware analysis uses one value for all tensions.

![Correlation of two records of a batch against the open probability, one line per condition](figures/06-correlation.svg)

*Figure 6. Exact correlation within a batch, computed from each condition's formula for this report, averaged over all pairs in the batch. C7 is left out because its memory comes from a moving curve.*

## The batch-aware interval

The batch-aware analysis keeps the fitted curve, and so it keeps the estimated area. It changes only the width.

![Drawing of four steps: fit the curve, compare batches, repeat the experiment, set the width](figures/07-method.svg)

*Figure 7. The batch-aware interval in four steps. The counts in the second panel are an example.*

It compares batches taken at the same tension. If they scatter more than coin tosses would, the excess gives an estimate of $\rho$, with negative values set to zero. It then repeats the whole experiment 199 times from the fitted curve, with batch probabilities drawn from a beta distribution that has this correlation. The pilot chooses again in every repeat. Each repeat gives one likelihood ratio, a measure of how far the true value lay from that repeat's best fit. The value that 95% of the repeats stay below, scaled by the variance factor, sets the interval.

It must be told which records share a batch. With batches of 10 the pilot has one batch at each tension, so its 90 records add nothing to the estimate of $\rho$.

The other analysis, the independent-record interval, inverts the likelihood ratio with the textbook cutoff and counts every record as new.

## The test

The method had passed earlier on one kind of memory, batches whose open probability is beta-distributed. That is the same kind the method assumes. The test asks whether it survives other kinds.

![Drawing of four steps of the test and the three parts of the passing rule](figures/08-test.svg)

*Figure 8. The order of the test and the rule for passing.*

The analyses, the rule and four predictions were written down first, after development runs that shaped the predictions. Someone other than the author of the analysis then chose the seven conditions and 64 seeds. A seed is the number that fixes the random draws. Each seed gives 32 runs, so each condition has 2048 runs for each plan.

An analysis passes a condition when at most 5% of runs have no interval, at least 93% of runs contain the true area, and the exact 95% binomial interval of that share contains 95%. A run without an interval counts as a miss. No run in any cell lacked one.

One change came after the conditions were read and before any of them was run in full. The correlation had been measured with a probability fixed at one half. A condition that moves the midpoint would then have shown none. The measurement now follows the moving curve. No limit, prediction or analysis changed, and no coverage depends on it. After the change, every condition was run once with 20 runs to check that the code ran, and nothing was changed after that.

## What happened

The first picture shows one of the hardest conditions with independent batches, one experiment per line. Orange lines are intervals that miss the true area. The table and the chart that follow count all runs.

![Two columns of 100 intervals each, records counted as independent and batch-aware, for the fast and slow memory condition](figures/09-intervals.svg)

*Figure 9. The first 100 stored runs of C6, fast and slow memory, two-stage plan. Each line is one experiment's 95% interval. Both columns show the same runs. The shares at the bottom count all 2048.*

![Coverage of both analyses in seven conditions for two plans](figures/10-coverage.svg)

*Figure 10. Share of 2048 runs whose interval contains the true area, per condition and plan. The line marks 95%.*

| Condition | Correlation in a batch | Independent: broad / two-stage | Batch-aware: broad / two-stage |
|---|---:|---:|---:|
| C1 No memory | 0.000 | 94.5 / 95.2% | 94.9 / 96.0% |
| C2 Weak Markov memory | 0.016 | 93.9 / 93.2% | 95.6 / 94.7% |
| C3 Strong Markov memory | 0.139 | 80.7 / 83.5% | 94.6 / 95.6% |
| C4 Latent autoregression | 0.285 | 86.4 / 84.9% | 96.7 / 95.6% |
| C5 Alternating records | −0.038 | 96.4 / 96.8% | 95.6 / 96.4% |
| C6 Fast and slow memory | 0.246 | 80.1 / 77.7% | 97.0 / 95.8% |
| C7 Midpoint wanders between batches | 0.325 | 33.4 / 34.1% | 69.6 / 70.4% |

All four predictions held.

1. Wherever $(m-1)\rho$ was at least 0.15, the independent-record interval covered too little with both plans (C3, C4, C6 and C7).
2. With independent batches, the two-state curve right and $(m-1)\rho$ at most 1.9, the batch-aware interval covered at least 93% and was nowhere significantly below 95% (C1 to C5).
3. With linked batches it covered too little. Only C7 tests this.
4. Where the batch-aware interval passed with both plans (C2 and C3), the two-stage plan was narrower, by 0.58 nm² (95% bootstrap interval 0.50 to 0.67) and 1.28 nm² (1.12 to 1.41) in the width that nine runs in ten stay below.

The rule is two-sided, so an interval can also fail by holding the truth too often.

![Coverage with exact intervals of the batch-aware analysis in the twelve cells with independent batches](figures/11-rule.svg)

*Figure 11. The batch-aware interval against the rule, in the twelve cells with independent batches. The four orange cells are too wide by the rule: C1 two-stage, C4 broad, C5 two-stage and C6 broad. They are not recommended, although they do not mislead in the dangerous direction.*

The two-stage plan does not protect against memory. With records counted as independent it covered less than the broad scan in C2, C4 and C6. In C3 it covered more, 83.5 against 80.7%, and further runs did not confirm that.

## Why

With independent batches the fitted area stays near the truth. What goes wrong is the width. A rough textbook value shows how much. If an interval is built for a variance that is too small by the factor $f$, its coverage is about $2\Phi(1.96/\sqrt{f})-1$, where $\Phi$ is the normal distribution function. This treats the estimate as normally distributed and the factor as the same at every tension.

![Coverage of the independent-record interval against the variance factor, with the textbook curve](figures/12-variance.svg)

*Figure 12. Independent-record coverage against the variance factor measured at half open. The orange curve is the textbook value, worked out for this report. C7 is drawn open because its batches are linked.*

The points follow the curve closely for C1, C2 and C5 and stay near it for C3. C4 and C6 lie above it. A likely reason, not tested here, is that their memory is weaker away from half open (Figure 6), so the factor at one half overstates it. C7 lies far below, because its fit is also off centre.

The batch-aware analysis has to estimate the correlation from the batches of one experiment. It can do so only roughly.

![For each condition and plan, the middle 90% and the median of the correlation estimated in single runs](figures/13-found.svg)

*Figure 13. Correlation estimated in single runs, before negative values are set to zero. The black bar is the value at half open. Where latent memory is weaker away from half open, the median lies below that bar.*

## The price

![Median width and the width nine runs in ten stay below, for both analyses, seven conditions and two plans](figures/14-width.svg)

*Figure 14. Width of the 95% interval.*

With no memory at all, the batch-aware interval is wider than needed: 4.13 against 3.65 nm² for the broad scan and 3.50 against 3.13 nm² for two-stage, in the width that nine runs in ten stay below. With strong Markov memory the broad scan needs 6.92 nm² where the independent analysis claimed 4.05. Where records are positively correlated, the median width and the nine-in-ten width of the batch-aware interval are both larger, though not in every run: in C3 with the broad scan it is the narrower one in 1.7% of runs. With alternating records the independent interval is already too wide, and there the median width of the batch-aware interval is slightly the smaller: 3.00 against 3.07 nm² (broad) and 2.70 against 2.76 nm² (two-stage).

## Where it breaks: a wandering midpoint

In C7 the midpoint moves by 0.83 mN/m (standard deviation) from batch to batch, and neighbouring batches share the movement.

![Drawing: shifted curves for single batches, and their flatter average against the curve at rest](figures/15-wander.svg)

*Figure 15. Why C7 is hard. The curves are a drawing of the mechanism.*

Two assumptions break at once. Batches are no longer independent: the correlation between batches at one tension is 0.036. And the probability, averaged over the movement, is flatter than the two-state curve at rest. A curve fitted to the averaged probability at the broad scan's tensions has an area of about 6.0 nm² and not 8.28. This model value was worked out after the result was seen.

With the wandering midpoint the independent-record interval contained the true area in 33.4% of runs with the broad scan and 34.1% with two-stage. With the same wander, batch-aware coverage reached only 69.6% (broad) and 70.4% (two-stage).

![Histograms of fitted areas with no memory and with a wandering midpoint](figures/16-areas.svg)

*Figure 16. Fitted areas of all 2048 broad-scan runs, in C1 and C7. The orange line is the model value of the flattened curve.*

The fitted areas were low on average, by 1.7 nm² (broad) and 1.6 nm² (two-stage). Both analyses share the fit. Widening an interval does not move its centre.

![Share of intervals that hold each possible value of the area, for no memory and for the wandering midpoint](figures/17-values.svg)

*Figure 17. Share of broad-scan intervals that contain each value on the horizontal axis. The dashed grey line is C1 with records counted as independent. Solid lines are C7. The green line marks 6.6 nm², the true area less the mean shift.*

The batch-aware intervals of C7 contain 6.6 nm² in 96.3% of runs, and the independent ones in 74.6%. So the batch-aware intervals are about wide enough for the scatter of the fit, around a value that is not the area of the channel. This was counted for this report after the result was known.

The test cannot say how much of the failure each broken assumption causes. Linked batches without a flattened curve were not tested.

## Where it breaks: labels and range

The earlier simulation with beta-distributed batches, where the method passed, also shows how it fails when its information is wrong.

![Drawing: true batches known, one batch per tension, and one simulated batch labelled as several](figures/18-labels.svg)

*Figure 18. Three states of knowledge about the batches. The records drawn are examples.*

With one batch per tension no two batches share a tension, and the correlation cannot be estimated. At a correlation of 0.1 the independent-record interval then contains the true area in only 54.6% (broad) and 61.7% (two-stage) of runs. Guessing the correlation from the scatter about the fitted curve passed in no setting. At correlation 0.1, when the records of one simulated batch are wrongly labelled as separate batches, the batch-aware interval contains the true area in 58.8% (broad) and 59.7% (two-stage) of runs.

![Left, coverage against correlation for both analyses in the earlier study. Right, three failures of the earlier study](figures/19-batches.svg)

*Figure 19. The earlier study, 2000 runs per setting on the left, 1000 to 2000 on the right.*

The pass also belongs to one area and one midpoint range. With twice the area and a correlation of 0.1 the broad scan gave no interval in 18.6% of 1000 runs and contained the true area in 78.6%. The two-stage plan contained it in 93.9%. A simpler correction, a tabulated cutoff in place of the repeats, passed three of six settings and was too wide in the other three.

## A second route

A separate program recomputed C3 and C7 with its own likelihood and new random numbers. It shares no code with the study.

![The eight coverages of the study and of the separate program, and the further runs for one cell](figures/20-second-route.svg)

*Figure 20. The study, the separate program, and 8000 further runs of the study's own code for the one cell that disagreed.*

Seven of its eight coverages lie within 1.1 standard errors of the table. The exception is the independent-record interval of the two-stage plan in C3: 79.6% against 83.5%. Another 8000 runs of the study's code gave 80.6%, so the table value is probably a high draw. It is undercoverage either way.

## Where to sample, if records are independent

The study also asks which tensions to use when the midpoint is unknown. This part assumes independent records throughout.

![Width and share of runs without an estimate for six sampling plans](figures/21-planner.svg){width=90%}

*Figure 21. 2000 runs per plan, independent records. A run without an estimate counts as infinitely wide, so a plan that fails in more than a tenth of runs has no nine-in-ten width.*

A pilot of 90 records followed by 450 placed by it gives a width of 3.11 nm² or less in nine runs in ten, against 3.64 for the best fixed scan tried, and neither plan failed. A narrow or displaced scan gives no estimate in 23.1 to 33.6% of runs. The gain from the pilot belongs to this area and midpoint range: at half the area it is 0.10 nm². With correlated records it says nothing.

## What to do with it

Count batches, not records, and record which batch each record came from.

The count of records overstates the evidence when records agree within a batch. The batch labels let the analysis find that out. Several batches at the same tension are needed, because a single batch has nothing to be compared with. If the midpoint may drift during the experiment, neither interval here should be trusted. Returning to a reference tension could help to detect drift. That was not simulated.

![Drawing of the whole study as a map with three branches and what was not done](figures/22-closing.svg){width=72%}

*Figure 22. The study on one page.*

## Limits

Every number is simulated and nothing was measured. The study has one area, one midpoint range and batches of 5 or 10. Its one condition with linked batches also changes the shape of the curve. The method does not test whether batches are independent, uses one correlation for all tensions, and takes tension as exact with no misread record. The 2048 runs come from 64 seeds of 32 independent streams each. The fitted area is the slope of a curve, not a measured size of a molecule. The order of design and results rests on the study's own written statement.

## Reproduce

```sh
python phase4.py          # the test, about 7 minutes on one core
python recheck.py         # the further runs of one cell
python show_phase4.py     # decision table, figures and page
python independent.py     # separate recalculation of C3 and C7
python attenuation.py     # the flattened curve of C7
python report/figures.py && python report/quoted.py --check
```

The values of every chart are in `report/data/`, and the live experiment is [experiment.html](experiment.html).

## References

1. S. I. Sukharev, W. J. Sigurdson, C. Kung and F. Sachs, "Energetic and spatial parameters for gating of the bacterial large conductance mechanosensitive channel, MscL", *J. Gen. Physiol.* 113, 525–540 (1999). [doi:10.1085/jgp.113.4.525](https://doi.org/10.1085/jgp.113.4.525)
2. G. Nath, K. K. Saha and S. Wang, "The impact of clustering binary data on relative risk towards a study of inferential methods", [arXiv:2207.01552](https://arxiv.org/abs/2207.01552) (2022).
