"""Compare plans for 540 observations when the midpoint is not known in advance.

All counts are simulated. Tension in mN/m, area in nm².
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
import json
from pathlib import Path
import numpy as np
from scipy.optimize import minimize
from scipy.special import expit
from scipy.stats import beta, chi2
from gate import fit, AREA, DESIGNS, KBT, UNIT

BUDGET, CENTRE, POINTS = 540, 10., 9
PILOT = (6., 14.)
ORDER = ['span', 'below', 'above', 'narrow', 'broad', 'two-stage', 'oracle', 'wrong pilot']
TUNE, EVAL, STRESS, MISFIT, GRID, ZERO, CLASH = 10000, 20000, 30000, 40000, 50000, 60000, 45000
LOGIT = KBT/UNIT                    # area × tension / LOGIT = log odds
OUT = Path('planner')


# ---- the simulated channel -------------------------------------------------
def truth(offset=0., area=AREA, kind='two'):
    """Probability of an 'open' record at each tension, for one hidden midpoint."""
    if kind not in ('two', 'any', 'full'):
        raise ValueError(f'unknown observation rule {kind}')

    def curve(x):
        y = np.asarray(x)-offset
        if kind == 'two':
            return expit((y-CENTRE)*area/LOGIT)
        part, full = .5*y-4.5, 2*y-20
        if kind == 'any':           # partial and full current both count
            return expit(np.logaddexp(part, full))
        return expit(full-np.logaddexp(0, part))    # only full current counts
    return curve


def draw(rng, curve, x, n, together=0.):
    """Open counts. `together` is the correlation between records at one tension."""
    p = curve(x)
    if together:
        size = 1/together-1
        p = np.clip(p, 1e-12, 1-1e-12)
        p = rng.beta(p*size, (1-p)*size)
    return rng.binomial(n, p)


# ---- plans -----------------------------------------------------------------
def scan(centre, half, total):
    if total % POINTS:
        raise ValueError('total does not divide over nine tensions')
    if centre-half < 0:
        raise ValueError('negative tension')
    return np.linspace(centre-half, centre+half, POINTS), np.full(POINTS, total//POINTS)


def place(x, k, n, logits):
    """Centre and half range of the second stage. Sees pilot counts only."""
    try:
        f = fit(x, k, n)
        centre, half = f['energy']*LOGIT/f['area'], logits*LOGIT/f['area']
        why = 'fit'
    except ValueError as exc:
        why = str(exc)
        if why == 'separation':
            centre, half = (x[k > 0].min()+x[k < n].max())/2, 1.5
        elif why == 'saturated':
            centre, half = (x.max() if k.sum() == 0 else x.min()), 2.
        elif why == 'flat or reversed':
            centre, half = (x.min()+x.max())/2, np.ptp(x)/2
        else:
            raise
    return float(np.clip(centre, x.min(), x.max())), float(np.clip(half, .5, 4.)), why


def offset(seed, reach=2.):
    return np.random.default_rng([seed, 99]).uniform(-reach, reach)


def sample(name, seed, setting, *, reach=2., area=AREA, kind='two', move=0., together=0.):
    """One run of one plan: tensions, open counts, totals, pilot note."""
    rng = np.random.default_rng([seed, ORDER.index(name)])
    d = offset(seed, reach)
    curve = truth(d, area, kind)
    note = ''
    if name in DESIGNS:
        x, n = np.linspace(*DESIGNS[name], POINTS), np.full(POINTS, BUDGET//POINTS)
    elif name == 'broad':
        x, n = scan(CENTRE, setting['broad_half'], BUDGET)
    elif name == 'oracle':
        x, n = scan(CENTRE+d, np.clip(setting['logits']*LOGIT/area, .5, 4), BUDGET)
    else:
        size = setting['pilot']
        x, n = scan(np.mean(PILOT), np.ptp(PILOT)/2, size)
        k = draw(rng, curve, x, n, together)
        guide = k
        if name == 'wrong pilot':
            other = truth(offset(seed+500000, reach), area, kind)
            guide = draw(rng, other, x, n, together)
        centre, half, note = place(x, guide, n, setting['logits'])
        x2, n2 = scan(centre, half, BUDGET-size)
        k2 = draw(rng, truth(d+move, area, kind), x2, n2, together)
        return np.r_[x, x2], np.r_[k, k2], np.r_[n, n2], note
    return x, draw(rng, curve, x, n, together), n, note


def project(x, n, curve):
    """Two-state area that minimizes expected loss at these tensions."""
    p, m = curve(x), n@x/n.sum()
    def loss(b):
        z = b[0]*(x-m)+b[1]
        r = expit(z)-p
        return (n@(np.logaddexp(0, z)-p*z)/n.sum(),
                np.array([n@(r*(x-m)), n@r])/n.sum())
    s = minimize(loss, [1., 0.], jac=True, method='BFGS', options=dict(gtol=1e-10))
    if abs(loss(s.x)[1]).max() > 1e-7:
        raise RuntimeError('projection did not converge')
    return s.x[0]*LOGIT


def clash(seed, scans=((8., 1.5), (11., 1.5)), kind='any'):
    """Two scans of one channel with a hidden partial state, each with 540 records."""
    out = []
    for i, (centre, half) in enumerate(scans):
        x, n = scan(centre, half, BUDGET)
        k = np.random.default_rng([seed, 60+i]).binomial(n, truth(kind=kind)(x))
        row = dict(centre=centre, half=half, target=float(project(x, n, truth(kind=kind))))
        try:
            f = fit(x, k, n)
            row.update(area=f['area'], low=f['low'], high=f['high'],
                       noticed=bool(f['deviance'] > chi2.ppf(.95, len(x)-2)))
        except ValueError as exc:
            row['outcome'] = str(exc)
        out.append(row)
    both = all('area' in r for r in out)
    apart = both and (out[0]['high'] < out[1]['low'] or out[1]['high'] < out[0]['low'])
    return dict(scans=out, apart=bool(apart), unnoticed=bool(both and not any(r['noticed'] for r in out)))


def one(task):
    name, seed, setting, case = task
    x, k, n, note = sample(name, seed, setting, **case)
    if n.sum() != BUDGET:
        raise AssertionError('budget')
    row = dict(design=name, seed=seed, offset=offset(seed, case.get('reach', 2.)),
               outcome='', area=None, low=None, high=None, deviance=None, dof=len(x)-2,
               pilot=note)
    try:
        f = fit(x, k, n)
        row.update(outcome='one-sided' if f['low'] == 0 else 'two-sided',
                   **{q: f[q] for q in ('area', 'low', 'high', 'deviance')})
    except ValueError as exc:
        row['outcome'] = str(exc)
    if case.get('kind', 'two') != 'two':
        row['target'] = project(x, n, truth(row['offset'], kind=case['kind']))
    return row


# ---- summaries -------------------------------------------------------------
FAILED = ('saturated', 'separation', 'flat or reversed')


def rate(k, n):
    """Share with an exact 95% binomial interval. Undefined for an empty group."""
    if not n:
        return dict(count=0, of=0, share=None, low=None, high=None)
    return dict(count=int(k), of=int(n), share=k/n,
                low=float(beta.ppf(.025, k, n-k+1)) if k else 0.,
                high=float(beta.ppf(.975, k+1, n-k)) if k < n else 1.)


def widths(rows):
    return np.array([np.inf if r['area'] is None else r['high']-r['low'] for r in rows])


def quantile(w, q):
    """Smallest width reached by at least a share q of all runs. Can be infinite."""
    return float(np.sort(w)[int(np.ceil(q*len(w)))-1])


def finite(v):
    return None if v is None or not np.isfinite(v) else float(v)


def summarize(rows, area=AREA):
    bad = {r['outcome'] for r in rows}-{'one-sided', 'two-sided', *FAILED}
    if bad:
        raise RuntimeError(f'unexpected outcome {bad}')
    good = [r for r in rows if r['area'] is not None]
    hit = sum(r['low'] <= area <= r['high'] for r in good)
    w = widths(rows)
    out = dict(runs=len(rows), failure=rate(len(rows)-len(good), len(rows)),
               reasons={q: sum(r['outcome'] == q for r in rows) for q in FAILED},
               one_sided=rate(sum(r['outcome'] == 'one-sided' for r in rows), len(rows)),
               coverage_all=rate(hit, len(rows)), coverage_fitted=rate(hit, len(good)),
               width_all_nm2={f'q{int(100*q)}': finite(quantile(w, q)) for q in (.5, .9)},
               width_fitted_nm2=None, bias_fitted_nm2=None)
    if good:
        g = w[np.isfinite(w)]
        a = np.array([r['area'] for r in good])
        out['width_fitted_nm2'] = dict(mean=g.mean(), se=g.std(ddof=1)/len(g)**.5 if len(g) > 1 else None,
                                       median=float(np.median(g)))
        out['bias_fitted_nm2'] = dict(mean=a.mean()-area, se=a.std(ddof=1)/len(a)**.5 if len(a) > 1 else None)
    if good and 'target' in good[0]:
        t = np.array([r['target'] for r in rows])
        out['target_nm2'] = dict(mean=t.mean(), q05=np.quantile(t, .05), q95=np.quantile(t, .95))
        out['target_coverage_fitted'] = rate(sum(r['low'] <= r['target'] <= r['high'] for r in good), len(good))
    out['flagged_fitted'] = rate(sum(r['deviance'] > chi2.ppf(.95, r['dof']) for r in good), len(good))
    notes = [r['pilot'] for r in rows if r['pilot']]
    if notes:
        out['pilot'] = {q: notes.count(q) for q in sorted(set(notes))}
    return out


def contrast(a, b, q=.9, draws=2000, seed=1):
    """Quantile difference a − b with a bootstrap over whole paired runs."""
    if [r['seed'] for r in a] != [r['seed'] for r in b]:
        raise ValueError('runs are not paired')
    u, v = widths(a), widths(b)
    rng = np.random.default_rng(seed)
    diff = []
    for _ in range(draws):
        i = rng.integers(len(u), size=len(u))
        s, t = quantile(u[i], q), quantile(v[i], q)
        diff.append(s-t if np.isfinite([s, t]).any() else np.nan)
    if np.isnan(diff).any():
        return dict(difference_nm2=None, low=None, high=None, note='both infinite in some resamples')
    lo, hi = np.sort(diff)[[int(.025*draws), int(.975*draws)-1]]
    x, y = quantile(u, q), quantile(v, q)
    return dict(difference_nm2=finite(x-y) if np.isfinite([x, y]).any() else None,
                low=finite(lo), high=finite(hi))


# ---- the study -------------------------------------------------------------
def runs(pool, names, first, count, setting, **case):
    tasks = [(m, s, setting, case) for m in names for s in range(first, first+count)]
    rows = list(pool.map(one, tasks, chunksize=50))
    return {m: rows[i*count:(i+1)*count] for i, m in enumerate(names)}


def tune(pool, count=300):
    """Choose both plans by the same number, on seeds used for nothing else."""
    table = []
    base = dict(broad_half=4., pilot=180, logits=3.)
    for h in (2., 2.5, 3., 4., 5.):
        r = runs(pool, ['broad'], TUNE, count, {**base, 'broad_half': h})['broad']
        table.append(dict(design='broad', broad_half=h, q90_nm2=finite(quantile(widths(r), .9)),
                          failures=sum(v['area'] is None for v in r)))
    for size in (90, 180, 270):
        for z in (2., 3., 4.):
            r = runs(pool, ['two-stage'], TUNE, count, {**base, 'pilot': size, 'logits': z})['two-stage']
            table.append(dict(design='two-stage', pilot=size, logits=z, q90_nm2=finite(quantile(widths(r), .9)),
                              failures=sum(v['area'] is None for v in r)))
    def best(name):
        return min((t for t in table if t['design'] == name),
                   key=lambda t: np.inf if t['q90_nm2'] is None else t['q90_nm2'])
    b, t = best('broad'), best('two-stage')
    return dict(broad_half=b['broad_half'], pilot=t['pilot'], logits=t['logits']), table


def by_offset(rows):
    edges = np.linspace(-2, 2, 9)
    out = []
    for a, b in zip(edges, edges[1:]):
        part = [r for r in rows if a <= r['offset'] < b]
        out.append(dict(offset=[a, b], failure=rate(sum(r['area'] is None for r in part), len(part)),
                        q90_nm2=finite(quantile(widths(part), .9))))
    return out


def grid_cell(task):
    """One page setting: the midpoint is fixed at 10 and the scan moves."""
    centre, half, count = task
    x, n = scan(centre, half, BUDGET)
    rows, first = [], None
    for seed in range(GRID, GRID+count):
        k = np.random.default_rng([seed, 50]).binomial(n, truth()(x))
        try:
            f = fit(x, k, n)
            r = dict(outcome='one-sided' if f['low'] == 0 else 'two-sided', deviance=f['deviance'],
                     area=f['area'], energy=f['energy'], low=f['low'], high=f['high'], dof=7, pilot='')
        except ValueError as exc:
            r = dict(outcome=str(exc), area=None, low=None, high=None, pilot='')
        if first is None:
            first = dict(open=k.tolist(), fit={q: r.get(q) for q in ('area', 'energy', 'low', 'high', 'outcome')})
        rows.append(r)
    s = summarize(rows)
    w = np.sort(widths(rows))
    return dict(centre=centre, half=half, example=first, summary=s,
                widths=[round(float(v), 3) for v in w if np.isfinite(v)])


CENTRES = [float(v) for v in np.arange(6, 14.1, .5)]
HALVES = [.08, .25, .5, 1., 1.5, 2., 2.5, 3., 4., 5.]


def study(out=OUT, scale=1., workers=2):
    count = lambda n: max(20, int(n*scale))
    out.mkdir(parents=True, exist_ok=True)
    with ProcessPoolExecutor(workers) as pool:
        setting, table = tune(pool, count(300))
        print('chosen on tuning seeds', setting, flush=True)
        main = runs(pool, ORDER, EVAL, count(2000), setting)
        data = dict(source='simulated', budget=BUDGET, area_nm2=AREA, expected_midpoint_mN_m=CENTRE,
                    offset_mN_m=[-2, 2], setting=setting, tuning=table,
                    seeds=dict(tuning=TUNE, evaluation=EVAL, stress=STRESS, misfit=MISFIT, page=GRID, zero_area=ZERO, clash=CLASH,
                               evaluation_runs=count(2000)),
                    designs={m: summarize(r) for m, r in main.items()},
                    by_offset={m: by_offset(main[m]) for m in ORDER},
                    contrast=dict(
                        two_stage_minus_broad=contrast(main['two-stage'], main['broad']),
                        two_stage_minus_span=contrast(main['two-stage'], main['span']),
                        wrong_pilot_minus_two_stage=contrast(main['wrong pilot'], main['two-stage']),
                        two_stage_minus_oracle=contrast(main['two-stage'], main['oracle'])))
        for m in ORDER:
            s = data['designs'][m]
            print(m, s['failure']['count'], s['coverage_all']['share'], s['width_all_nm2'], flush=True)
        print(data['contrast'], flush=True)
        cases = {'offset ±0.5': dict(reach=.5), 'offset ±4': dict(reach=4.),
                 'half area': dict(area=AREA/2), 'twice area': dict(area=2*AREA),
                 'records correlated 0.02': dict(together=.02), 'records correlated 0.1': dict(together=.1)}
        some = ['span', 'broad', 'two-stage']
        data['stress'] = {}
        for label, case in cases.items():
            r = runs(pool, some, STRESS, count(1000), setting, **case)
            data['stress'][label] = dict(
                designs={m: summarize(v, case.get('area', AREA)) for m, v in r.items()},
                two_stage_minus_broad=contrast(r['two-stage'], r['broad']))
        r = runs(pool, ['two-stage'], STRESS, count(1000), setting, move=.5)
        data['stress']['midpoint moves 0.5 between stages'] = dict(designs={'two-stage': summarize(r['two-stage'])})
        null = runs(pool, ['broad', 'two-stage'], ZERO, count(10000), setting, area=0.)
        data['zero_area'] = {m: dict(excludes_zero=rate(sum(r['area'] is not None and r['low'] > 0 for r in v), len(v)),
                                     failure=rate(sum(r['area'] is None for r in v), len(v)))
                             for m, v in null.items()}
        some = ['span', 'narrow', 'broad', 'two-stage']
        data['misfit'] = {kind: {m: summarize(v) for m, v in
                                 runs(pool, some, MISFIT, count(1000), setting, kind=kind).items()}
                          for kind in ('two', 'any', 'full')}
        pairs = {kind: [clash(s, kind=kind) for s in range(CLASH, CLASH+count(1000))] for kind in ('two', 'any')}
        data['clash'] = {kind: dict(target_nm2=[q['target'] for q in v[0]['scans']],
                                    apart=rate(sum(q['apart'] for q in v), len(v)),
                                    apart_and_unnoticed=rate(sum(q['apart'] and q['unnoticed'] for q in v), len(v)))
                         for kind, v in pairs.items()}
        cells = list(pool.map(grid_cell, [(c, h, count(300)) for h in HALVES for c in CENTRES], chunksize=4))
    (out/'results.json').write_text(json.dumps(data, indent=1, allow_nan=False, ensure_ascii=False)+'\n')
    (out/'grid.json').write_text(json.dumps(dict(
        source='simulated', midpoint_mN_m=CENTRE, area_nm2=AREA, energy_kBT=20., centres=CENTRES, halves=HALVES,
        runs=count(300), cells=cells), separators=(',', ':'), allow_nan=False)+'\n')
    with open(out/'runs.csv', 'w', newline='') as stream:
        w = csv.writer(stream, lineterminator='\n')
        w.writerow(['design', 'seed', 'offset_mN_m', 'outcome', 'area_nm2', 'low_nm2', 'high_nm2', 'deviance', 'pilot'])
        for m in ORDER:
            for r in main[m]:
                w.writerow([m, r['seed'], f"{r['offset']:.5f}", r['outcome']]
                           + ['' if r[q] is None else f'{r[q]:.6g}' for q in ('area', 'low', 'high', 'deviance')]
                           + [r['pilot']])
    return data


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out', type=Path, default=OUT)
    p.add_argument('--scale', type=float, default=1., help='fraction of the runs, 0.1 for a quick look')
    p.add_argument('--clash', action='store_true', help='print two scans of one channel that disagree, and stop')
    a = p.parse_args()
    if a.clash:
        for r in clash(CLASH)['scans']:
            print(f"scan {r['centre']-r['half']:g} to {r['centre']+r['half']:g} mN/m:",
                  f"area {r['area']:.2f} nm², interval {r['low']:.2f} to {r['high']:.2f}, misfit noticed: {r['noticed']}"
                  if 'area' in r else r['outcome'])
    else:
        study(a.out, a.scale)
