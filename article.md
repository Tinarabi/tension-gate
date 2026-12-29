# Can a narrow interval be confidently wrong?

Pull on a patch of membrane and a channel opens. Record it 540 times at several tensions. The slope of the opening curve gives an effective area. How often does a nominal 95% interval contain that area?

With fast and slow memory in the two-stage simulation, counting records as independent drove coverage down to 77.7% at worst among plans with independent batches. The batch-aware interval held the true area in 94.6 to 97.0% of runs across those plans. Eight of twelve cells pass the rule and four are too wide by it. **When the midpoint wanders between batches, both analyses fail.**

![Two columns of simulated 95% intervals for the same 60 experiments. With records counted as independent many intervals miss the true area. The batch-aware intervals are wider and few miss](report/figures/a09-intervals.svg)

*Sixty simulated experiments with fast and slow memory, two-stage plan, analysed two ways. Orange intervals miss the true area. The shares at the lower right count all 2048 runs.*

[Change the plan and the memory offline](report/experiment.html).

## The experiment

The channel has two states. At tension σ the probability of an open record is

$$
p(\sigma)=\frac{1}{1+\exp[-(\sigma-\sigma_{1/2})\,\Delta A/k_BT]},
$$

Here $\Delta A$ is the area change, $k_BT$ the thermal energy at 300 K and $\sigma_{1/2}$ the tension of half opening, drawn between 8 and 12 mN/m. The simulation uses 8.284 nm². A measured MscL curve gave 6.5 nm² and showed intermediate states [1].

Two plans spend the same 540 records. The *broad scan* uses nine fixed tensions from 7 to 13 mN/m. The *two-stage* plan spends 90 records on a pilot from 6 to 14 mN/m, then places the other 450 where the pilot says the curve rises.

## Why memory costs information

An open channel may still be open a moment later. Its next record carries less information than a fresh one.

![Ten independent records above ten records of one batch with strong memory, which hold runs of equal values](report/figures/a02-idea.svg)

*Ten records, two amounts of evidence.*

Take a batch of m records at one tension. If the records are independent, the number open has variance m p(1−p). If the mean pairwise correlation is ρ, the variance is

$$
m\,p(1-p)\,[1+(m-1)\rho],
$$

the form used for clustered yes-or-no data [2]. With m = 10 and ρ = 0.139 the factor is 2.25: at p = ½ the batch carries about as much information about p as 4.4 independent records.

The *batch-aware* analysis keeps the same fitted curve. It estimates ρ from how batches at one tension scatter around their common fraction, then repeats the whole experiment 199 times from the fitted curve with beta-distributed batch probabilities, letting the pilot choose again each time. The 95% point of those repeats, scaled by the factor above, sets how wide the interval must be. It needs to know which records share a batch. With batches of 10, as in every test condition but C4, the pilot has one batch at each tension, so its 90 records add nothing to the estimate of ρ.

![Left, open shares of single batches against tension with the fitted and true curves. Right, the two intervals of the same run against the true area](report/figures/a04-one-run.svg)

*One experiment, chosen because only the batch-aware interval holds the true area. The batches scatter far more than independent records would.*

## The test

The [design](PHASE4.md) set a two-sided rule before the conditions were opened. At most 5% of runs may lack an interval. Coverage must reach 93% and its exact 95% binomial interval must include 95%. Before the full runs, the correlation calculation was adjusted to follow a moving midpoint.

The batch-aware interval had been tested on [beta-distributed batches](NOTES.md): in batches of 10 at a correlation of 0.1 it covered 94.9% (broad) and 95.5% (two-stage) where the independent-record interval covered 83.7% and 85.9%. The older failure with one batch per tension was recounted from its seeds: 523 and 583 of 1000 intervals held the true area. Batches contain 10 records except in C4, which uses 5.

## What happened

Imagine that every interval contains the same wrong value. The intervals can be very narrow and still miss the truth every time. Coverage asks how often a fixed target falls inside the interval when the entire experiment is repeated, including the pilot. The scoring here uses the full area of 8.284 nm². Rounding that target to 8.28 before scoring changes some decisions near the endpoints.

Read each pair as broad scan followed by two-stage.

| Condition | Correlation in a batch | Independent: broad / two-stage | Batch-aware: broad / two-stage |
|---|---:|---:|---:|
| C1 No memory | 0.000 | 94.5 / 95.2% | 94.9 / 96.0% |
| C2 Weak Markov memory | 0.016 | 93.9 / 93.2% | 95.6 / 94.7% |
| C3 Strong Markov memory | 0.139 | 80.7 / 83.5% | 94.6 / 95.6% |
| C4 Latent autoregression | 0.285 | 86.4 / 84.9% | 96.7 / 95.6% |
| C5 Alternating records | −0.038 | 96.4 / 96.8% | 95.6 / 96.4% |
| C6 Fast and slow memory | 0.246 | 80.1 / 77.7% | 97.0 / 95.8% |
| C7 Midpoint wanders between batches | 0.325 | 33.4 / 34.1% | 69.6 / 70.4% |

*Coverage in 2048 simulated runs per cell. Every run returned an interval. Correlations at the resting midpoint include the wander in C7.*

![Share of runs holding the true area for seven conditions, two plans and two analyses](report/figures/a10-coverage.svg)

*The same table as a picture. The dashed line is 95%.*

All four predictions held:

1. Wherever (m−1)ρ was at least 0.15, the independent-record interval covered too little with both plans (C3, C4, C6, C7).
2. With independent batches, the two-state curve right and (m−1)ρ at most 1.9, the batch-aware interval covered at least 93% and was nowhere significantly below 95% (C1 to C5).
3. With linked batches it covered too little. Only C7 tests this.
4. Where the batch-aware interval passed with both plans (C2, C3), the two-stage plan was narrower: by 0.58 nm² (95% bootstrap interval 0.50 to 0.67) and 1.28 nm² (1.12 to 1.41) in the width reached by nine runs in ten.

## What it costs, and where it overshoots

With no memory at all, the batch-aware interval is wider than needed: 4.13 against 3.65 nm² for the broad scan and 3.50 against 3.13 nm² for two-stage, nine runs in ten. With strong Markov memory the broad scan needs 6.92 nm² where the independent analysis claimed 4.05.

![Median width and nine-in-ten width of both analyses in seven conditions](report/figures/a14-width.svg)

*Width of the interval. The symbol is the median and the tick is the width that nine runs in ten stay below.*

Passing is a two-sided rule. The batch-aware interval was *too wide* by it in four of the twelve cells with independent batches: C1 two-stage, C4 broad, C5 two-stage and C6 broad, covering 96.0 to 97.0%. In C5 the batch-aware median is slightly smaller, 3.00 against 3.07 nm² (broad) and 2.70 against 2.76 nm² (two-stage).

## Where both fail

In C7 the midpoint wanders with standard deviation 0.83 mN/m. The batch-aware interval covers only 69.6% on the broad scan and 70.4% on the two-stage plan.

- Batches are not independent (correlation 0.036 between batches at one tension).
- The probability, averaged over the movement, is flatter than the two-state curve at rest. A curve fitted to the averaged probability at the broad scan's tensions has an area of about 6.0 nm², not 8.28.

The fitted areas were low on average, by 1.7 nm² (broad) and 1.6 nm² (two-stage) for the independent fit that both analyses share. Widening an interval does not move its centre. The [projection](attenuation.py) came later. This test cannot separate the effects of drift and flattening.

![Share of intervals holding each value of the area, showing that the wandering midpoint moves the peak away from the true area](report/figures/a17-values.svg)

*Which values the broad-scan intervals contain. With no memory (dashed) the curve peaks at the true area. With a wandering midpoint it peaks near 6.6 nm², which is not the area of the channel.*

Keep batch identities and acquisition order. Repeat a reference tension to check for drift. Cutting one long trace into pieces cannot establish independence.

## Limits

These simulations assume exact tension and perfect classification of open records. Only one condition links batches. The earlier batch-aware result failed when the area doubled.
A separate program ([`independent.py`](independent.py)) recomputed C3 and C7 with new random numbers and its own likelihood. Seven of its eight coverages lie within 1.1 standard errors of the table. The exception is the independent-record interval of two-stage in C3: 79.6% against 83.5%. A further 8000 runs of the study's own code gave 80.6%, so the table value is probably a high draw. It is undercoverage either way.

The [technical report](report/report.md) gives the reproduction commands and the [index](report/README.md) links each figure to its data.

## References

1. S. I. Sukharev, W. J. Sigurdson, C. Kung and F. Sachs, "Energetic and spatial parameters for gating of the bacterial large conductance mechanosensitive channel, MscL", *J. Gen. Physiol.* 113, 525–540 (1999). [doi:10.1085/jgp.113.4.525](https://doi.org/10.1085/jgp.113.4.525)
2. G. Nath, K. K. Saha and S. Wang, "The impact of clustering binary data on relative risk towards a study of inferential methods", [arXiv:2207.01552](https://arxiv.org/abs/2207.01552) (2022).
