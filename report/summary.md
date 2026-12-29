# Can a narrow interval be confidently wrong?

A simulated channel is recorded 540 times as open or closed, and a curve fit gives a 95% interval for the area by which it grows on opening. Records taken together can agree with each other. What happens to the interval then?

![Coverage of both analyses in seven conditions and two sampling plans](figures/a10-coverage.svg){width=88%}

*Simulated. Share of 2048 runs whose interval holds the true area.*

**The result.** With independent batches, treating records as independent gave coverage as low as 77.7% (fast and slow memory, two-stage). Across the same conditions the batch-aware interval covered in 94.6 to 97.0% of runs.

**What failed.** Of twelve cells with independent batches, eight pass and four are too wide by the rule. When the midpoint of the curve wanders from batch to batch, the independent analysis held the area in 33.4% of runs (broad scan) and the batch-aware one in only 69.6% (broad) and 70.4% (two-stage). The fitted areas are low on average, and a wider interval does not move its centre.

**What it costs.** With no memory the batch-aware width that nine runs in ten stay below is 4.13 against 3.65 nm² (broad scan). With strong Markov memory on the broad scan it is 6.92 where the independent analysis claimed 4.05 nm².

**What to do.** Count batches, not records, and write down which batch each record came from.

**Where it stops.** Nothing was recorded from a channel. One condition links the batches, and it also flattens the curve, so linked batches alone are untested.
