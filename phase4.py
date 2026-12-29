"""Test the accepted interval on channels whose records are correlated in new ways.

The estimator, the plans and the interval method are those of `batches.py` and
are not changed here. Only the generator of the records differs. All records
are simulated. Tension in mN/m, area in nm².
"""
import argparse
import csv
import gzip
import hashlib
import io
import json
import os
from pathlib import Path
import numpy as np
import batches as B
import designs as D
from gate import DESIGNS

HERE = Path(__file__).parent
OUT = HERE/'dependence'
ANALYSES = ('independent', 'known', 'estimated', 'replayed')
CHUNK, CALIBRATION, BOOT, RUNS = 100, 4000, 7, 2000
UNEQUAL, STOPPED = 'unequal batches', 'no convergence'
B.FAILED += (UNEQUAL, STOPPED)      # both stay in the denominator


# ---- generators used before the test conditions were opened ----------------
def chain(rng, p, length, lam):
    """Records of a stationary two-state Markov channel, one row per probability.

    p is the share of time open. lam is the correlation of neighbouring records.
    """
    u = rng.random((len(p), length))
    out = np.empty(u.shape, bool)
    out[:, 0] = u[:, 0] < p
    for t in range(1, length):
        out[:, t] = u[:, t] < p+lam*(out[:, t-1]-p)
    return out


class Pilot:
    """`trace` cuts one recording per tension into batches, so batches are not independent."""
    @staticmethod
    def sample(cond, rng, curve, x, n, size, stage, memory):
        p, lam, J = curve(x), cond['parameters']['lambda'], n//size
        if cond['parameters'].get('trace'):
            return chain(rng, p, n, lam).reshape(len(x), J, size).sum(-1)
        return chain(rng, np.repeat(p, J), size, lam).sum(-1).reshape(len(x), J)


# ---- one run ---------------------------------------------------------------
def offset(gen, cond, seed):
    return getattr(gen, 'offset', lambda c, s: D.offset(s))(cond, seed)


def stream(seed, tag, ci, plan, stage=0):
    return np.random.default_rng([seed, tag, ci, D.ORDER.index(plan), stage])


def stages(gen, cond, ci, plan, seed, area):
    """The stage list of `batches.sample`, with records from the test generator."""
    m, memory = cond['records_per_batch'], {}

    def take(i, curve, x, n):
        n = int(n[0])
        if n % m:
            raise ValueError(UNEQUAL)
        k = gen.sample(cond, stream(seed, 801, ci, plan, i), curve, x, n, m, i, memory)
        if np.shape(k) != (len(x), n//m):
            raise RuntimeError('generator shape')
        return x, np.asarray(k), m

    curve = D.truth(offset(gen, cond, seed), area)
    if plan in DESIGNS:
        return [take(0, curve, np.linspace(*DESIGNS[plan], D.POINTS), np.full(9, 60))]
    if plan == 'broad':
        return [take(0, curve, *D.scan(D.CENTRE, B.SETTING['broad_half'], D.BUDGET))]
    x, n = D.scan(np.mean(D.PILOT), np.ptp(D.PILOT)/2, B.SETTING['pilot'])
    first = take(0, curve, x, n)
    guide = first[1].sum(-1)
    if plan == 'wrong pilot':
        other = D.truth(offset(gen, cond, seed+500000), area)
        guide = take(2, other, x, n)[1].sum(-1)
    elif plan != 'two-stage':
        raise ValueError(f'unknown plan {plan}')
    centre, half, _ = D.place(x, guide, n, B.SETTING['logits'])
    return [first, take(1, curve, *D.scan(centre, half, D.BUDGET-B.SETTING['pilot']))]


def one(gen, cond, ci, plan, seed, area, analyses, rho):
    """Every analysis of one run. A failure is kept as its reason."""
    row = dict(seed=seed, offset=float(offset(gen, cond, seed)), found=None, freedom=None, fits={})
    marginal = getattr(gen, 'marginal', None)
    try:
        s = stages(gen, cond, ci, plan, seed, area)
    except ValueError as exc:
        if str(exc) != UNEQUAL:
            raise
        row['fits'] = {q: dict(outcome=UNEQUAL) for q in analyses}
        return row
    plan_code = 'two-stage' if plan == 'wrong pilot' else plan
    for q in analyses:
        try:
            fits, found, freedom = B.analyse(s, plan_code, rho, stream(seed, 802, ci, plan), (q,))
            row['fits'][q] = fits[q]
            if freedom is not None:
                row['found'], row['freedom'] = found, freedom
        except RuntimeError as exc:
            if str(exc) != STOPPED:
                raise
            row['fits'][q] = dict(outcome=STOPPED)
    if marginal:
        x, _, n = B.flat(s)
        row['target'] = float(D.project(x, n, marginal(cond, D.truth(row['offset'], area))))
    return row


# ---- what correlation does the generator actually have? ---------------------
def calibrate(gen, cond, ci, reps=CALIBRATION):
    """Correlation of two records at open probability one half.

    within: both in one batch. between: in two batches at one tension.
    """
    m = cond['records_per_batch']
    n = 60 if 60 % m == 0 else m*max(2, 60//m)
    x, J = np.full(D.POINTS, D.CENTRE), n//m
    half = D.truth(0., B.AREA)      # one half at these tensions, and it follows a moving midpoint
    rng = np.random.default_rng([ci, 803])
    z = np.concatenate([gen.sample(cond, rng, half, x, n, m, 0, {})-m/2 for _ in range(reps)])
    square = (z**2).mean()/(m/4)
    cross = ((z.sum(1)**2-(z**2).sum(1)).mean()/(J*(J-1)*m*m/4)) if J > 1 else 0.
    return dict(within=float((square-1)/(m-1)) if m > 1 else 0., between=float(cross))


def reference(within):
    """The correlation handed to the reference analysis."""
    return 0. if within < .001 else round(min(within, .99), 4)


# ---- study -----------------------------------------------------------------
def spawn(seeds, runs=RUNS):
    """At least `runs` independent run seeds, K from each supplied seed: {run seed: (seed, k)}."""
    K = -(-runs//len(seeds))
    out = {int(np.random.SeedSequence([s, k]).generate_state(1, np.uint64)[0]): (s, k)
           for k in range(K) for s in seeds}
    if len(out) != K*len(seeds):
        raise ValueError('supplied seeds repeat')
    return out


def collect(job, seeds, store):
    gen, cond, ci, plan, area, analyses, rho = job
    rows = []
    for a in range(0, len(seeds), CHUNK):
        part = seeds[a:a+CHUNK]
        name = store/f"{ci}_{plan.replace(' ', '-')}_{a}_{len(part)}.json"
        if not name.exists():
            made = [one(gen, cond, ci, plan, s, area, analyses, rho) for s in part]
            name.with_suffix('.part').write_text(json.dumps(made, allow_nan=False))
            os.replace(name.with_suffix('.part'), name)
        rows += json.loads(name.read_text())
    return rows


def run(settings, gen, out, limit=None, reps=CALIBRATION):
    seeds, origin = settings['seeds'][:limit], settings.get('origin', {})
    area, plans = settings['area_nm2'], settings['plans']
    analyses = tuple(q for q in settings['analyses'] if q != 'scatter')
    if settings['budget_records'] != D.BUDGET or set(analyses)-set(ANALYSES):
        raise ValueError('settings ask for another budget or analysis')
    code = b''.join((HERE/q).read_bytes() for q in ('gate.py', 'designs.py', 'batches.py', 'phase4.py'))
    if gen is not Pilot:
        code += Path(gen.__file__).read_bytes()
    key = hashlib.sha256(code+json.dumps(settings, sort_keys=True).encode()).hexdigest()[:16]
    store = HERE/'local/phase4'/key
    store.mkdir(parents=True, exist_ok=True)
    out.mkdir(parents=True, exist_ok=True)
    data = dict(source='simulated', budget=D.BUDGET, area_nm2=area, runs=len(seeds), replays=B.REPLAYS,
                conditions=[])
    lines = io.StringIO()
    w = csv.writer(lines, lineterminator='\n')
    w.writerow(['condition', 'plan', 'records_per_batch', 'supplied_seed', 'k', 'run_seed', 'offset_mN_m', 'found_correlation', 'freedom',
                'target_nm2'] + [f'{m}_{c}' for m in ANALYSES for c in ('outcome', 'area_nm2', 'low_nm2', 'high_nm2')])
    show = lambda v: '' if v is None else f'{v:.6g}'
    for ci, cond in enumerate(settings['conditions']):
        rho = calibrate(gen, cond, ci, reps)
        part = dict(id=cond['id'], role=cond['role'], records_per_batch=cond['records_per_batch'],
                    model_formula=cond['model_formula'], parameters=cond['parameters'],
                    correlation=rho, reference_correlation=reference(rho['within']), plans={})
        kept = {}
        for plan in plans:
            rows = kept[plan] = collect((gen, cond, ci, plan, area, analyses, reference(rho['within'])), seeds, store)
            found = [r['found'] for r in rows if r['found'] is not None]
            part['plans'][plan] = dict(
                analyses={m: B.summarize(rows, m, area) for m in analyses},
                found_correlation=dict(of=len(found), mean=float(np.mean(found)) if found else None))
            for r in rows:
                line = [cond['id'], plan, cond['records_per_batch'],
                        *origin.get(r['seed'], (r['seed'], 0)), r['seed'], f"{r['offset']:.5f}",
                        show(r['found']), show(r['freedom']), show(r.get('target'))]
                for m in ANALYSES:
                    f = r['fits'].get(m, {})
                    line += [f.get('outcome', ''), *(show(f.get(c)) for c in ('area', 'low', 'high'))]
                w.writerow(line)
            print(cond['id'], plan, {m: (s['coverage']['count'], s['failure']['count'], s['verdict'])
                                     for m, s in part['plans'][plan]['analyses'].items()}, flush=True)
        if {'broad', 'two-stage'} <= set(plans):
            part['width'] = {}
            for m in analyses:
                both = all(part['plans'][p]['analyses'][m]['verdict'] == 'passes' for p in ('two-stage', 'broad'))
                part['width'][m] = dict(compared=both)
                if both:
                    part['width'][m]['two_stage_minus_broad'] = D.contrast(
                        *(B.view(kept[p], m) for p in ('two-stage', 'broad')), seed=BOOT)
        data['conditions'].append(part)
    (out/'results.json').write_text(json.dumps(data, indent=1, allow_nan=False)+'\n')
    with open(out/'runs.csv.gz', 'wb') as raw, gzip.GzipFile('', 'wb', 9, raw, mtime=0) as z:
        z.write(lines.getvalue().encode())
    return data


def pilot_settings():
    """Development conditions. Markov correlations near 0.02, 0.1 and 0.3 for batches of 10."""
    conds = [dict(id=i, role='development', records_per_batch=10, model_formula='Pilot', parameters=p)
             for i, p in (('independent', {'lambda': 0.}), ('markov-weak', {'lambda': .0975}),
                          ('markov-middle', {'lambda': .383}), ('markov-strong', {'lambda': .69}),
                          ('trace-cut', {'lambda': .9, 'trace': 1}))]
    return dict(area_nm2=B.AREA, budget_records=D.BUDGET, plans=['broad', 'two-stage'], analyses=list(ANALYSES),
                conditions=conds, seeds=list(range(310000, 310400)))


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--pilot', action='store_true', help='development conditions, written to local/pilot')
    p.add_argument('--limit', type=int, help='only the first runs of each condition, for a quick look')
    p.add_argument('--out', type=Path)
    a = p.parse_args()
    if a.pilot:
        run(pilot_settings(), Pilot, a.out or HERE/'local/pilot', a.limit)
    else:
        import formulas
        settings = json.loads((OUT/'settings.json').read_text(encoding='utf8'))
        origin = spawn(settings['seeds'])
        settings.update(seeds=list(origin), origin=origin)
        run(settings, formulas, a.out or (HERE/'local/quick' if a.limit else OUT), a.limit)
