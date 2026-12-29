# Can a narrow interval be confidently wrong?

**Yes, when records remember each other and the analysis assumes they do not.** A simulated channel is recorded 540 times as open or closed, and a curve fit gives a 95% interval for its area.

![Simulated 95% intervals for the same experiments analysed two ways. Counted as independent, many miss the true area](report/figures/a09-intervals.png)

In seven test conditions, kept unseen until the analysis was fixed, the interval that counts records as independent contains the true area in as few as 77.7% of runs when batches are independent of each other (fast and slow memory, two-stage plan). The interval that estimates the correlation from batches contains it there in 94.6 to 97.0% of runs. Eight of those twelve cells pass the rule fixed in advance and four are too wide by it. Where records are positively correlated, its median width and the width that nine runs in ten stay below are larger, though not in every run. When the midpoint wanders from batch to batch, which also flattens the average curve, the independent-record interval contains the true area in 33.4% of runs (broad scan) and the batch-aware interval in only 69.6% (broad) and 70.4% (two-stage).

![Coverage of both analyses in seven conditions and two sampling plans](report/figures/a10-coverage.png)

[![The live experiment: simulated intervals arriving for two analyses](report/figures/experiment.jpg)](report/experiment.html)

**[Try the live experiment](report/experiment.html)** · [article](article.md) · [technical report](report/report.pdf) · [summary](report/summary.pdf) · [slides](report/slides.pdf) · [figures and data](report/README.md)

![Ten independent records and ten records of one batch with memory](report/figures/a02-idea.png)

## Told the batches, told them wrongly

An [earlier simulation](batches/index.html) used batches of 10. At a correlation of 0.1 the usual interval contains the true area in 83.7% of runs (broad scan) and 85.9% (two-stage). The batch-aware one contains it in 94.9% and 95.5%. Nine runs in ten reach 6.18 and 5.16 nm², not 3.96 and 3.32.

| Batches of 10, broad / two-stage | Correlation 0 | 0.02 | 0.1 |
|---|---:|---:|---:|
| Independent records: contains true area | 95.0 / 94.4% | 92.6 / 92.3% | 83.7 / 85.9% |
| Batch-aware, replayed: contains true area | 95.5 / 94.9% | 94.5 / 94.5% | 94.9 / 95.5% |
| Independent records: width reached by 9 in 10 | 3.67 / 3.14 nm² | 3.73 / 3.18 nm² | 3.96 / 3.32 nm² |
| Batch-aware, replayed: width reached by 9 in 10 | 4.16 / 3.55 nm² | 4.50 / 3.90 nm² | 6.18 / 5.16 nm² |

- With one batch per tension at correlation 0.1, the independent interval contains the true area in only 54.6% (broad) and 61.7% (two-stage) of runs.
- At correlation 0.1 with simulated batches split across labels, the batch-aware interval contains it in 58.8% and 59.7% of runs (broad and two-stage respectively).
- A simpler correction passed three of the six settings and was too wide in the rest.
- With twice the area the broad scan gave no interval in 18.6% of 1000 runs and contained the true area in 78.6%. The two-stage plan contained it in 93.9%.

## Run it

```sh
python3.13 -m venv .venv && . .venv/bin/activate
python -m pip install -r requirements.txt
python -m unittest            # all tests
python phase4.py              # the test
python report/figures.py      # the charts
```

## What is where

| Path | Content |
|---|---|
| `report/` | report, article page, summary, slides, live experiment, figures and tables |
| [`NOTES.md`](NOTES.md) | the earlier front page: batch study, sampling plans, older runs |
| [`PHASE4.md`](PHASE4.md), [`DESIGN.md`](DESIGN.md), [`methods.md`](methods.md) | what was fixed in advance, and the methods |
| `dependence/`, `batches/`, `planner/` | saved results |

## Limits

Everything is simulated. No channel was recorded. The batch labels must be known. Only one condition links the batches, and there neither analysis should be treated as safe.
