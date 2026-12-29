"""Collect every number quoted in the documents, from the saved results. Run from the repository root: python report/quoted.py [--check]"""
import csv
import gzip
import json
import math
import sys
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import attenuation
import designs
import phase4

N = {}


def add(key, text, what, file):
    N[key] = dict(text=text, what=what, file=file)


def load(name):
    return json.loads((ROOT/name).read_text())


def table(name):
    with (ROOT/name).open() as stream:
        return list(csv.DictReader(stream))


def pct(k, n):
    """Percentage with one decimal, halves rounded up."""
    return f'{math.floor(1000*k/n + 0.5)/10:.1f}'


# The seven conditions
add('exact area', str(load('dependence/settings.json')['area_nm2']), 'generator area in square nanometres', 'dependence/settings.json')
D = 'dependence/decisions.csv'
rows = table(D)
cells = {(r['condition'], r['analysis'], r['plan']): r for r in rows}
runs = int(rows[0]['runs'])
add('runs', f'{runs:,}', 'runs per condition and plan', D)
for r in rows:
    k, n = int(r['covered']), int(r['runs'])
    add(f"cover {r['condition']} {r['analysis']} {r['plan']}", f"{pct(k, n)}% ({k} of {n})", 'runs whose interval holds the true area', D)
    add(f"missing interval {r['condition']} {r['analysis']} {r['plan']}", r['no_interval'], 'runs without an interval', D)
    add(f"correlation {r['condition']}", f"{float(r['within']):.3f}, between batches {float(r['between']):.3f}", 'correlation at half open', D)
aware = [r for r in rows if r['analysis'] == 'replayed' and r['condition'] != 'C7']
alone = [r for r in rows if r['analysis'] == 'independent' and r['condition'] != 'C7']
share = lambda r: int(r['covered'])/int(r['runs'])
add('aware range', f"{100*min(map(share, aware)):.1f} to {100*max(map(share, aware)):.1f}%", 'batch-aware coverage, independent batches', D)
add('alone worst', f"{100*min(map(share, alone)):.1f}%", 'lowest independent-record coverage, independent batches', D)
passes = sum(r['verdict'] == 'passes' for r in aware)
add('cells', f'{passes} pass, {len(aware) - passes} too wide, {len(aware)} cells', 'batch-aware cells with independent batches, six conditions and two plans', D)
for plan in ('broad', 'two-stage'):
    for analysis in ('independent', 'replayed'):
        x = 100*share(cells['C7', analysis, plan])
        add(f'in 100 C7 {analysis} {plan}', f'{x:.0f} of 100', 'C7 coverage as a count in 100', D)

# Variance factor and what ten records are worth
rho = float(cells['C3', 'replayed', 'broad']['within'])
factor = 1 + 9*round(rho, 3)
add('factor C3', f'{factor:.2f}, {10/factor:.1f}', 'variance factor and worth of ten records at correlation 0.139', D)

# Widths, gains of the pilot and the replayed fits
S = 'dependence/results.json'
saved = load(S)
R = list(csv.DictReader(gzip.open(ROOT/'dependence/runs.csv.gz', 'rt')))
for c in ('C1', 'C2', 'C3', 'C4', 'C5', 'C6', 'C7'):
    for plan in ('broad', 'two-stage'):
        here = [r for r in R if r['condition'] == c and r['plan'] == plan]
        for a in ('independent', 'replayed'):
            entry = [e for e in saved['conditions'] if e['id'] == c][0]['plans'][plan]['analyses'][a]['width_nm2']
            add(f'width {c} {plan} {a}', f"median {entry['q50']:.2f}, nine in ten {entry['q90']:.2f}", 'interval width, nm²', S)
        narrower = np.mean([float(r['replayed_high_nm2']) - float(r['replayed_low_nm2']) < float(r['independent_high_nm2']) - float(r['independent_low_nm2']) for r in here])
        add(f'narrower {c} {plan}', f'{100*narrower:.1f}%', 'runs where the batch-aware interval is the narrower one', 'dependence/runs.csv.gz')
area = saved['area_nm2']
add('area', f'{area:.2f}', 'true area, nm²', S)
for entry in saved['conditions']:
    for name, gain in entry['width'].items():
        if gain.get('two_stage_minus_broad'):
            g = gain['two_stage_minus_broad']
            add(f"pilot gain {entry['id']} {name}", f"{-g['difference_nm2']:.2f} ({-g['high']:.2f} to {-g['low']:.2f})", 'two-stage narrower than broad, nine-in-ten width, nm²', S)
for c in ('C1', 'C7'):
    for plan in ('broad', 'two-stage'):
        x = np.array([float(r['independent_area_nm2']) for r in R if r['condition'] == c and r['plan'] == plan])
        add(f'bias {c} {plan}', f'{x.mean() - area:+.2f}, {x.mean() - area:+.1f}, size {abs(x.mean() - area):.1f}', 'mean fitted area less the truth, nm²', 'dependence/runs.csv.gz')

# C7: the flattened curve, the wander and the value the intervals surround
settings = load('dependence/settings.json')
c7 = [c for c in settings['conditions'] if c['id'] == 'C7'][0]['parameters']
add('wander', f"{c7.get('s', .83):.2f}, {c7.get('psi', .87):.2f}", 'standard deviation of the midpoint (mN/m) and link between batches', 'dependence/settings.json')
add('flattened', f'{float(np.atleast_1d(attenuation.projected())[0]):.1f}', 'area of the curve fitted to the flattened probability, nm²', 'attenuation.py')
bias = abs(float(N['bias C7 broad']['text'].split(',')[0]))
line = round(area - bias, 1)
for a in ('independent', 'replayed'):
    here = [r for r in R if r['condition'] == 'C7' and r['plan'] == 'broad']
    holds = sum(float(r[f'{a}_low_nm2']) <= line <= float(r[f'{a}_high_nm2']) for r in here)
    add(f'holds shifted {a}', f'{pct(holds, len(here))}% hold {line:.1f}', 'C7 broad intervals that hold the true area less the mean shift', 'dependence/runs.csv.gz')

# The separate program and the further runs
for r in load('dependence/independent.json'):
    add(f"second {r['condition']} {r['analysis']} {r['plan']}", f"{pct(r['covered'], r['runs'])}% of {r['runs']}, {abs(r['difference_in_se']):.1f} standard errors", 'the separate program', 'dependence/independent.json')
largest = max(abs(r['difference_in_se']) for r in load('dependence/independent.json') if abs(r['difference_in_se']) < 2)
add('second agreement', f'{largest:.1f}', 'largest difference of the seven that agree, standard errors', 'dependence/independent.json')
again = load('dependence/recheck.json')
add('further runs', f"{pct(again['covered'], again['runs'])}% ({again['covered']} of {again['runs']})", 'further runs of the cell that disagreed', 'dependence/recheck.json')

# The charts made for this report
misses = table('report/data/04-one-run-intervals.csv')
add('one run', '; '.join(', '.join(f'{k} {v}' for k, v in r.items()) for r in misses), 'the run drawn in Figure 4', 'report/data/04-one-run-intervals.csv')
first = [r for r in R if r['condition'] == 'C6' and r['plan'] == 'two-stage']
for count in (100, 60):
    parts = [sum(not float(r[f'{a}_low_nm2']) <= area <= float(r[f'{a}_high_nm2']) for r in first[:count]) for a in ('independent', 'replayed')]
    add(f'first {count} misses', f'{parts[0]} and {parts[1]} of {count}', 'misses among the first stored runs of C6, two-stage', 'dependence/runs.csv.gz')

# The earlier study with beta-distributed batches
B = 'batches/results.json'
batch = load(B)
for part in ('main', 'controls'):
    for i, e in enumerate(batch[part]):
        for name, a in e['analyses'].items():
            bits = []
            c = a['coverage']
            bits.append(f"{pct(c['count'], c['of'])}% held ({c['count']} of {c['of']})")
            if a.get('width_nm2', {}).get('q90') is not None:
                bits.append(f"nine in ten {a['width_nm2']['q90']:.2f}")
            f = a['failure']
            bits.append(f"no interval {pct(f['count'], f['of'])}% ({f['count']} of {f['of']})")
            if 'excludes_zero' in a:
                bits.append(f"excludes zero {pct(a['excludes_zero']['count'], a['excludes_zero']['of'])}%")
            add(f"batch {part} {i} {e['condition']} {e['plan']} m={e['batch_size']} rho={e['correlation']} {name}", ', '.join(bits), 'earlier batch study', B)
for plan, a in batch['archive'].items():
    if isinstance(a, dict):
        add(f'archive {plan}', f"{a['covered']} of {a['runs']}", 'older runs recounted from their seeds', B)

for i, e in enumerate(batch['width']):
    g = e.get('two_stage_minus_broad') or {}
    if 'difference_nm2' in g:
        add(f"batch width {i} m={e['batch_size']} rho={e['correlation']} {e['analysis']}", f"{g['difference_nm2']:.2f} ({g['low']:.2f} to {g['high']:.2f})", 'two-stage minus broad, nine-in-ten width, nm²', B)

# Sampling plans, independent records
P = 'planner/results.json'
plans = load(P)
for name, d in plans['designs'].items():
    w = d['width_all_nm2']['q90']
    f = d['failure']
    add(f'plan {name}', f"{'not reached' if w is None else f'{w:.2f}'}, no estimate {pct(f['count'], f['of'])}%, {f['count']} of {f['of']}", 'nine-in-ten width (nm²) and runs without estimate', P)
add('pilot gain independent', f"{-plans['contrast']['two_stage_minus_broad']['difference_nm2']:.2f}", 'two-stage narrower than broad, nm²', P)
add('pilot gain half area', f"{-plans['stress']['half area']['two_stage_minus_broad']['difference_nm2']:.2f}", 'the same at half the area', P)

for scan, r in enumerate(designs.clash(designs.CLASH)['scans']):
    add(f'partly open scan {scan}', f"{r['area']:.2f} ({r['low']:.2f} to {r['high']:.2f})", 'area of one scan of a channel with a partly open state, nm²', 'designs.py')

# Fixed inputs and design counts, not results
settings_quoted = [
    '95', '540', '8.28', '2048', '2,048', '199', '64', '32', '20', '7', '6', '12', '9', '5', '10', '100', '60', '50', '90', '450', '13', '14', '8', '1', '2', '3', '4', '0',
    '93', '0.15', '1.9', '0.1', '0.02', '½', '0.5', '300', '6.5', '2000', '1000', '2,000', '8000',
    '113', '525', '540', '1999', '2207.01552', '2022', '10.1085', '3.13', '3.14']
out = json.dumps(dict(numbers=N, settings=settings_quoted), indent=1, ensure_ascii=False) + '\n'
path = ROOT/'report/numbers.json'
if '--check' in sys.argv:
    if not path.exists() or path.read_text() != out:
        sys.exit('report/numbers.json does not follow from the saved results; run python report/quoted.py')
else:
    path.write_text(out)
print(f'{len(N)} numbers')
