# Estimating an effective slope

At 300 K define ΔG = ΔG₀ − σΔA. With positive area A in nm², tension x in mN/m and g = ΔG₀/(kBT), the log open-to-closed weight ratio is z = xA × 10⁻²¹ J/(kBT) − g. A mN/m multiplied by a nm² contributes 10⁻³ × 10⁻¹⁸ J. Normalizing the two weights gives p = expit(z). The simulation uses A = 8.283894 nm² and g = 20 so z = 2x − 20. At x = 10 the weights agree and p = 0.5. We assume calibrated tension, independent equilibrium samples and no pressure conversion.

## Count model

At nine equally spaced tensions in each scan generate k open counts out of n = 60. Use NumPy default generator seed 0 for illustrations and seeds 1–300 for Monte Carlo runs, reusing seed IDs across designs. Sum k log(1 + exp(−z)) + (n−k) log(1 + exp(z)) with stable log-addition to minimize negative log likelihood up to a constant.

Center x and divide by its range, obtaining u. For fixed slope b on u, solve Σ(np−k) = 0 for the intercept by bracketing. The remaining slope score Σu(np−k) increases monotonically because the profiled curvature is the weighted spread in u, weights np(1−p). Use a bracketed root and reject score residuals above 10⁻⁷ counts. A single distinct tension lacks rank. Flat or decreasing fits violate the positive-slope assumption. All-open, all-closed and separated data (minimum open tension ≥ maximum closed tension) lack finite positive interior solutions. Seed 98 below the midpoint is separated. No imputed slope enters the average.

For each successful fit invert a likelihood-ratio cutoff of 3.84146 for area after refitting the intercept. Include zero as the limiting endpoint if supported. The plotted region uses joint cutoffs 2.30 and 5.99146 on twice the loss increase. Evaluate on a 451 × 601 grid in area and logit at mean tension and map back to energy. The envelope projects the outer region onto probabilities. This grid visualization is approximate. Interval endpoints use continuous root finding. These asymptotic cutoffs are unreliable near separation. The slope/intercept correlation is −Σwx / √(Σw Σwx²) on uncentered tension. Flag fitted probabilities within 0.001 of either limit. For the seed 0 below-midpoint example the deviance is just 1.93 but area spans 2.51–18.55 nm².

For symmetric observations 20/100 and 80/100 at 9 and 11, logits are ±log(4), fixing midpoint 10 and slope log(4). The test checks the solution to nine decimal places and both likelihood endpoints to seven places. For the independent seed 98 spanning scan, a 0.05 by 0.05 area-energy grid finds 8.75 nm², within one grid cell of the optimized 8.702857. The continuous fit improves loss by 0.00217.

## Hidden conducting state

Assign statistical weights 1, exp(0.5x−4.5), exp(2x−20) to closed, partial and fully open states. Count either conducting state as open. Fitting one logistic curve now estimates an effective slope. At equal budget, mean area falls 4.48 nm² below the full-branch parameter, and no interval out of 300 contains that value. The one-sided exact 95% upper limit on that fraction is 1−0.05^(1/300) ≈ 1%. It is a different estimand. An exploratory deviance cutoff of 14.067 (χ² with seven degrees of freedom) flags 46% versus 4.33% of spanning two-state runs. Sparse bins limit this calibration. A passing goodness-of-fit check cannot exclude substates.

For the two-state table Monte Carlo SE is √[p̂(1−p̂)/300] for unconditional interval success. It quantifies simulation noise only. The comparisons omit temporal dependence and tension error.

## Which sign is the correlation

`slope_intercept_corr` in the stored results is the correlation between the slope and the intercept of the log odds. The intercept is −g, so it is negative, −0.997 for the example. The contour figure plots area against zero-tension energy, +g. There the same relation is positive, +0.997, and the region leans up to the right. Both are correct. Differences of an independently written loss in (area, energy) give the positive value to 10⁻⁴, and so do repeated fits.

## Plans with an unknown midpoint

`designs.py` compares plans of 540 observations when the midpoint of each run is 10 mN/m plus a uniform offset between −2 and 2. A plan sees counts, never the offset. [The protocol](DESIGN.md) defines each plan, the seeds and the criterion.

A run without a finite positive estimate counts as an infinitely wide interval. Sort all 2000 widths, failures last. The width reached by nine in ten runs is the 1800th. It does not exist when more than a tenth of runs fail. Coverage is given over all runs, where a failure is a miss, and over fitted runs only. The lower coverage over all runs therefore measures missing estimates, not wrong intervals. A flat or reversed sample can still bound the area from above. We do not report that bound.

On the tuning seeds the best broad scan was 10 ± 3 mN/m out of five ranges. The best two-stage plan used a pilot of 90 and a second stage of ± 4 units of fitted log odds, out of nine pairs. The evaluation used other seeds.

| Comparison of the width reached by 9 in 10 runs | Difference (nm²) | 95% bootstrap interval |
|---|---:|---:|
| Two-stage − broad | −0.52 | −0.56 to −0.47 |
| Two-stage − plan that knows the curve | +0.14 | +0.12 to +0.18 |
| Second stage placed by another run's pilot − two-stage | +1.86 | +1.75 to +1.98 |

The last row is the negative control. With a pilot from the wrong channel the plan is worse than the broad scan. A misleading pilot therefore does harm. This control does not separate what a correct pilot adds from what a different spread of tensions adds. In 77 of 2000 runs the pilot itself could not be fitted. The second stage then used the gap between open and closed counts.

Without retuning, the gain over the broad scan is 0.38 nm² for offsets up to 0.5 mN/m and 4.67 nm² for offsets up to 4 mN/m. It is 0.10 nm² at half the area and 3.63 nm² at twice the area. At a 0.5 mN/m shift of the midpoint between the stages, coverage is 94.8% (93.2 to 96.1).

**A cost.** With zero area the open probability is one half everywhere. The interval should exclude zero on the positive side in about 2.5% of runs. The broad scan gives 2.49% (2.19 to 2.81), two-stage 3.99% (3.61 to 4.39), both in 10000 runs. A possible reason, not tested here, is that a pilot which happens to slope upward chooses where the rest is measured. Coverage at the true area of 8.28 nm² shows no such loss.

**Correlated records.** A shared fluctuation at each tension with correlation 0.02 lowers coverage to 81.6% (broad) and 83.3% (two-stage). At 0.1 it is 52.3% and 58.3%. Counting correlated records as independent makes every plan overconfident.

## What a two-state fit aims at when there are three states

For each run we minimize the expected loss at the tensions used, with the three-state probabilities in place of counts. That gives the target of the two-state fit. The full-branch area is 8.28 nm².

| Counts as open | Plan | Mean target (nm²) | Contains 8.28 | Contains own target, fitted runs | Misfit noticed, fitted runs |
|---|---|---:|---:|---:|---:|
| any current | stored 7.5–12.5 | 3.95 | 0.9% | 97.2% | 29.7% |
| any current | broad | 3.75 | 0.1% | 97.2% | 37.9% |
| any current | two-stage | 3.02 | 0.0% | 96.2% | 40.3% |
| full current only | stored 7.5–12.5 | 6.92 | 46.5% | 94.5% | 4.3% |
| full current only | broad | 6.91 | 49.2% | 95.5% | 4.2% |
| full current only | two-stage | 6.87 | 40.3% | 95.4% | 1.0% |

The intervals do their job for a target that depends on the plan. When any current counts as open, the two-stage plan is the most precise and never contains the full area in 1000 runs. When only full current counts, the misfit is almost never noticed. The deviance test is approximate because counts near none or all open are sparse. With the correct model it rejects 0.8 to 7.1% of fitted runs instead of 5%.

## Checks of the comparison

Every plan was sampled 40 times on separate seeds, with a pilot of 180 and a range of 3 units of log odds. One saved run of each plan is also recomputed from its seed with the chosen setting. An independent Newton fit in centred tension agrees with each area to 10⁻⁶ relative. At each interval end the loss rises by 1.92073 within 10⁻⁵. A linear program confirms that each separated or saturated sample has no finite maximum and that each fitted one has. Flat or reversed samples have a non-positive slope in the Newton fit.

## Records in correlated batches

With correlation rho inside a batch of m records, the open count of a batch is beta-binomial with variance mp(1−p)(1 + (m−1)rho). `batches.py` writes its log likelihood as sums of log(p + ig), log(1 − p + ig) and log(1 + ig) with g = rho/(1−rho), so that g = 0 is exactly the independent likelihood. The reference analysis profiles the midpoint at each area and inverts the likelihood ratio.

The estimated analyses keep the independent-record fit and widen its interval. For each tension with at least two batches, the scatter of batch fractions is compared with the scatter expected inside batches. The pooled ratio gives rho-hat, negative values are set to zero, and the likelihood-ratio cutoff is multiplied by 1 + (m−1)rho-hat. The cutoff is then either an F quantile with Satterthwaite degrees of freedom or the 95% point of 199 repeats of the whole experiment, in which the pilot chooses again and rho is estimated again. Both forms need to know which records belong to which batch. A repeat without a fit counts as infinite. If more than about 5% of repeats have none, there is no cutoff and no interval.

With one batch per tension no two batches share a tension, so this estimate does not exist. Taking the scatter about the fitted curve instead assumes the curve is right. It passed in no setting here.

The replayed analysis passed for this area and midpoint range only. With twice the area and correlation 0.1 it gave no interval in 186 of 1000 broad runs and covered 786. It covered 939 of 1000 two-stage runs.

Holding the second stage fixed in the repeats, instead of letting the pilot choose again, was checked in 1000 runs of the two-stage plan with batches of 10. The covered counts were 957 against 959 at correlation 0 and 942 against 938 at 0.1. This study therefore does not show that replaying the pilot choice matters.

Where coverage passes, the two-stage plan reaches a smaller width than the broad scan. With batches of 10 and correlation 0.1 the difference of the widths reached by 9 in 10 runs is −1.02 nm² (95% bootstrap interval −1.22 to −0.89) for the replayed analysis.

For zero area the independent interval of the two-stage plan excludes zero in 10.85% of runs at correlation 0.1. The estimated interval does so in 4.25%, above the nominal 2.5%.

## Test on other kinds of memory

[The design](PHASE4.md) and `phase4.py` run the unchanged plans and analyses on seven generators (`formulas.py`), given in `dependence/settings.json`. Each supplied seed s gives 32 runs with run seeds from `SeedSequence([s, k])`. The correlation of two records in one batch and in two batches at one tension is measured with 4000 calls of each generator at the two-state curve's midpoint. A run whose records per tension do not divide into batches, or whose fit does not converge, has no interval and stays in the denominator; neither happened.

Time-correlated records within a batch are covered by this test. Batches of unequal size are still refused.
