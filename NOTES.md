# Earlier front page and detailed notes

The front page of this study as it stood before the report was written. The tables and commands here remain the reference for the older comparisons.

# Can a narrow interval be confidently wrong?

**Yes, when records remember each other and the analysis assumes they do not.** A simulated channel is recorded 540 times as open or closed. In seven test conditions, kept unseen until the analysis was fixed, the interval that counts records as independent contains the true area in as few as 77.7% of runs when batches are independent of each other. The interval that estimates the correlation from batches contains it there in 94.6 to 97.0% of runs; eight of those twelve cells pass the rule fixed in advance and four are too wide by it. Where records are positively correlated, its median width and the width that nine runs in ten stay below are larger than those of the independent-record interval, though not in every run. When the midpoint wanders from batch to batch, which links the batches and also flattens the average curve, the independent-record interval contains the true area in 33.4% of runs (broad scan) and the batch-aware interval in only 69.6% (broad) and 70.4% (two-stage).

![Share of simulated runs whose interval holds the true area, and interval width, for seven kinds of memory and two plans](figures/dependence.png)

**[Read the article](article.md)** or **[open the page](dependence/index.html)** (no network needed). [Design](PHASE4.md) · [Decision table](dependence/decisions.csv) · [Every run](dependence/runs.csv.gz). Simulated data only; 2048 runs per condition and plan.

```sh
python phase4.py && python show_phase4.py   # the test, then table, figures and page
```

## Does the interval still cover when records come in batches?

A tension-gated channel is recorded 540 times as open or closed. Records taken together often fluctuate together. If they do, does a 95% interval for the effective area still contain the true value 95% of the time?

**Not if the records are counted as independent.** In simulation, with batches of 10 records and a correlation of 0.1 within a batch, the usual interval contains the true area in 83.7% of runs (broad scan) and 85.9% (pilot, then 450 placed by it). An interval that estimates the correlation from the batches and replays the plan contains it in 94.9% and 95.5%. It is much wider: nine runs in ten reach 6.18 and 5.16 nm², not 3.96 and 3.32.

![Left: share of simulated runs whose 95% interval holds the true area, against the correlation within a batch of 10. The independent-record interval falls from about 95% to 84 and 86%. The batch-aware interval stays between 94 and 96%. Right: the batch-aware interval is wider, up to 6.2 nm² for the broad scan.](batches/coverage.png)

| Batches of 10, broad / two-stage | Correlation 0 | 0.02 | 0.1 |
|---|---:|---:|---:|
| Independent records: contains true area | 95.0 / 94.4% | 92.6 / 92.3% | 83.7 / 85.9% |
| Batch-aware, replayed: contains true area | 95.5 / 94.9% | 94.5 / 94.5% | 94.9 / 95.5% |
| Independent records: width reached by 9 in 10 | 3.67 / 3.14 nm² | 3.73 / 3.18 nm² | 3.96 / 3.32 nm² |
| Batch-aware, replayed: width reached by 9 in 10 | 4.16 / 3.55 nm² | 4.50 / 3.90 nm² | 6.18 / 5.16 nm² |

2000 simulated runs per setting. The true area is 8.28 nm² and the midpoint of each run lies anywhere from 8 to 12 mN/m. A run without an interval would count as a miss; none of these had that problem.

**[Open the batch page](batches/index.html)** in a browser. It needs no network. It shows coverage and failures beside width, says what each recommendation assumes, and exports single runs, including runs without an estimate.

**You need to know which records belong together.** Without that, no interval here should be treated as safe.

- **One batch per tension and stage.** The correlation cannot be estimated, and the batch-aware analyses give no interval. At a correlation of 0.1 the independent-record interval contains the true area in only 54.6% (broad) and 61.7% (two-stage) of runs. Guessing the correlation from the scatter about the fitted curve did not pass in any setting.
- **Wrong batch labels.** When the records of one real batch are wrongly treated as separate batches of 10, the replayed interval contains the true area in 58.8% and 59.7% of runs at a correlation of 0.1.
- **The simpler correction is sometimes too wide.** Dividing the likelihood by the estimated variance inflation passed three of the six settings above. In the other three it was too conservative.
- **Another area or midpoint range.** The replayed interval passed for an area of 8.28 nm² and midpoints from 8 to 12 mN/m. That does not carry over to every design. With twice the area and a correlation of 0.1 the broad scan gave no interval in 18.6% of 1000 runs and contained the true area in 78.6%. The two-stage plan contained it in 93.9%.
- **Narrow scans still fail.** The 9.92–10.08 mN/m scan gives no interval in more than 5% of runs, whatever the analysis.
- **The model.** Fluctuations are beta-distributed, batches are independent, the correlation is the same at every tension, the curve has two states and tension is exact. Correlation in time within a channel was not simulated here; the test at the top of this page does that. All batches must have the same size. The gain from a pilot was tested for this area and midpoint range only.

[Protocol](DESIGN.md) · [Methods](methods.md) · [Every run](batches/runs.csv.gz) · [Results](batches/results.json)

```sh
python3.13 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python -m unittest                          # all tests
python batches.py --archive                 # recount the earlier correlated result
python batches.py --scale 0.02 --out local/batches-quick   # a small version
python batches.py                           # full study, hours on one core
python show_batches.py                      # figure and page
```

The full study runs in one process. It saves chunks of 100 runs under `local/chunks` and resumes from them.

## Where should we sample if records are independent?

You have 540 open-or-closed observations of a tension-gated channel and only a rough idea where it opens. Which tensions should you use, and how often will you end up with no answer at all? Everything in this section assumes independent records. [Figure of widths and failures](planner/plans.png).

**Spend 90 observations on a pilot, then place the other 450.** In simulation, nine in ten runs then give a 95% interval for the effective area no wider than 3.11 nm². The best fixed scan we tried gives 3.64 nm². The gain is 0.52 nm² (95% interval 0.47 to 0.56). Neither plan failed in 2000 runs.

The bigger lesson is what a narrow or misplaced scan hides. It gives no estimate in 23 to 34% of runs. Looking only at the runs that worked, its intervals seem fine: they contain the true area 96% of the time. Counting a run without an estimate as a miss, that falls to between 64 and 74%.

**[Open the planner](planner/index.html)** in a browser. It needs no network. Slide the centre and the range, and watch the failed runs appear beside the interval widths.

| Plan, 540 observations each | No estimate | Contains true area, fitted runs | Contains true area, all runs | Width reached by 9 in 10 runs |
|---|---:|---:|---:|---:|
| Pilot, then 450 placed by it | 0% | 95.8% | 95.8% | 3.11 nm² |
| Broad, 7–13 mN/m | 0% | 95.5% | 95.5% | 3.64 nm² |
| Stored scan, 7.5–12.5 | 0% | 94.3% | 94.3% | 3.65 nm² |
| Stored scan, 9.92–10.08 | 23.1% | 96.2% | 74.0% | not reached |
| Stored scan, 11.7–14 | 31.6% | 96.3% | 65.8% | not reached |
| Stored scan, 6–8.3 | 33.6% | 96.5% | 64.1% | not reached |

A run with no estimate counts as a miss and as infinitely wide in the last two columns. The true area is 8.28 nm². The midpoint of each run lies anywhere from 8 to 12 mN/m and no plan is told where. With 2000 runs, a 95% interval on any percentage here is at most 2.3 points either side. All data are simulated.

With the environment above:

```sh
python designs.py --clash               # one channel, two scans, two answers
python designs.py --scale 0.02 --out local/quick   # a small version, about 10 s
```

The full comparison takes 3 to 4 minutes with two processes on an 8-core ARM64 laptop. The second command redraws the figure and the page.

```sh
python designs.py
python show.py
```

To try your own scan, change the two numbers after `scan(` (centre and half range in mN/m):

```sh
python -c "from designs import *; x,n=scan(9,2,540); k=draw(np.random.default_rng(1),truth(),x,n); print(fit(x,k,n))"
```

### Limits

- **The gain depends on the channel.** Both plans were tuned for this area and this ±2 mN/m uncertainty. At half the area the pilot gains only 0.10 nm², at twice the area 3.63. With the midpoint known to ±0.5 mN/m it gains 0.38, with ±4 it gains 4.67.
- **Tension is taken as exact.** The study does not convert pressure or patch radius to tension, and does not simulate errors in either. It also assumes that no record is misread as open or closed.
- **The pilot has a cost.** For a channel with no tension dependence, the two-stage interval wrongly excludes zero in 4.0% of 10000 runs. A fixed scan does so in 2.5%, as it should.
- **Observations must be independent.** With a correlation of 0.1 between observations at the same tension, the intervals contain the true area in only 58% (two-stage) or 52% (broad) of runs, in an earlier stress case of 1000 runs with one batch per tension and stage. The two-stage plan uses 18 tensions and the broad scan 9, so this is not evidence that a pilot protects against correlation.
- **A partly open state changes the answer.** If any current counts as open, two scans of the same simulated channel give 2.00 (1.23 to 2.79) and 6.47 (5.03 to 8.08) nm². Neither fit looks wrong. For this pair of scans the intervals fail to overlap in 92% of runs. With the correct model that happens in 0.8%. The pair was picked to show the effect.
- The fitted area is the slope of a curve. It is not a measured molecular size, and it cannot identify how the protein moves.

### The original experiment

Four fixed scans around a known midpoint, with 300 repetitions each, are kept unchanged. The [first range selector](index.html), its [summary](summary.csv), its [example counts](results.json) and [the notebook](recovery.ipynb) come from

```sh
python gate.py
python study.py
python -Xfrozen_modules=off check_notebook.py
```

There the narrow scan failed in 39 of 300 runs. Its quoted 22.16 nm² width was a mean over the other 261.

[Protocol](DESIGN.md), written before the comparison, with later changes listed · [Methods](methods.md) · [Every run](planner/runs.csv) · [Results](planner/results.json). [Sukharev et al.](https://pubmed.ncbi.nlm.nih.gov/10102934/) motivate the partly open state. The parameters here are chosen for teaching.
