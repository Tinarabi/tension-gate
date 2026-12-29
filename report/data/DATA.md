# Data behind the figures

Each file holds the values drawn in the figure with the same number. Article figures (a04, a09, a10, a14, a17) use the table of the same number. Everything is simulated. `report/figures.py` writes all files from the saved results, the study's code and saved seeds. Tensions are in mN/m and areas in nm².

| File | One row is | Columns |
|---|---|---|
| `04-one-run.csv` | one batch of one saved run | `stage` (1 pilot, 2 second stage), `tension_mN_m`, `batch`, `open` records, `records` in the batch |
| `04-one-run-intervals.csv` | one analysis of that run | `analysis` (independent, or replayed for batch-aware), `area_nm2`, `low_nm2`, `high_nm2`, `true_area_nm2`, `fitted_energy_kBT`, `midpoint_mN_m` of the run, `run_seed` |
| `05-records.csv` | one record. **Made for this report** | `condition`, `batch`, `record`, `open` (1 or 0) |
| `06-correlation.csv` | one open probability. **Made for this report** | `open_probability`, then the exact correlation within a batch for conditions C1 to C6 |
| `09-intervals.csv` | one interval of C6, two-stage | `analysis`, `run` in saved order, `run_seed`, `low_nm2`, `high_nm2`, `holds` the true area (1 or 0) |
| `10-coverage.csv` | one condition, plan and analysis | `condition`, `name`, `plan`, `analysis`, `covered` and `runs`, `share_percent`, exact 95% limits `low_percent` and `high_percent`, `verdict` of the rule |
| `11-rule.csv` | one batch-aware cell with independent batches | `condition`, `plan`, `share_percent`, `low_percent`, `high_percent`, `verdict` |
| `12-variance.csv` | one condition and plan | `condition`, `plan`, `variance_factor` at half open, `coverage_percent` of the independent interval, `textbook_percent` (**made for this report**), `batches_linked` (1 or 0) |
| `13-found.csv` | one condition and plan | `q05`, `median`, `q95` and `mean` of the correlation found in single runs, `value_at_half` |
| `14-width.csv` | one condition, plan and analysis | `median_nm2`, `nine_in_ten_nm2` |
| `16-areas.csv` | one histogram bin | `condition`, `plan`, `from_nm2`, `to_nm2`, `runs` |
| `17-values.csv` | one value of the area | `value_nm2`, then the share (%) of broad-scan intervals holding it: C1 independent, C7 independent, C7 batch-aware. **Counted for this report** |
| `19-batches.csv` | one point of the earlier study | `panel`, `case`, `plan`, `analysis`, `correlation`, `share_percent`, `runs` |
| `20-second-route.csv` | one cell recomputed | `condition`, `plan`, `analysis`, `study_percent`, `study_runs`, `separate_percent`, `separate_runs`, `difference_in_se` in standard errors. The last row is the further runs |
| `21-planner.csv` | one sampling plan, independent records | `plan`, `width_nine_in_ten_nm2` (empty when not reached), `no_estimate_percent`, `runs` |
