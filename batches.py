"""Does the interval still cover when records come in correlated batches?

Every plan still uses 540 open-or-closed records. Records in one batch share a
fluctuation of the open probability. Batches are independent of each other.
All counts are simulated. Tension in mN/m, area in nm².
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
from scipy.optimize import brentq
from scipy.special import expit, logit
from scipy.stats import binom, f as fisher
import designs as D
from gate import AREA, CUT, DESIGNS, fit

OUT = Path('batches')
SETTING = dict(broad_half=3., pilot=90, logits=4.)     # frozen by the earlier comparison
PLANS = ('broad', 'two-stage', 'narrow')
SIZES = (5, 10, 0)                  # records per batch, 0 = one batch per tension and stage
RHOS = (0., .02, .1)                # correlation of two records in one batch
METHODS = ('independent', 'known', 'estimated', 'replayed', 'scatter')
COLUMNS = (*METHODS, 'held')       # order of the analyses in runs.csv.gz
REPLAYS = 199
EVAL, CONTROL, NULL, BOOT = 200000, 210000, 220000, 7
RUNS, CONTROLS, CHUNK = 2000, 1000, 100
FAILED = (*D.FAILED, 'no cutoff', 'not estimable')


# ---- sampling --------------------------------------------------------------
def batches(rng, p, n, size, rho):
    """Open counts per batch, shape (..., tensions, batches), and the batch size."""
    size = size or n
    if n % size:
        raise ValueError('records do not divide into batches')
    p = np.repeat(np.asarray(p)[..., None], n//size, axis=-1)
    if rho:
        t = 1/rho-1
        p = np.clip(p, 1e-12, 1-1e-12)
        p = rng.beta(p*t, (1-p)*t)
    return rng.binomial(size, p), size


def stage(rng, curve, x, n, size, rho):
    k, m = batches(rng, curve(x), int(n[0]), size, rho)
    return x, k, m


def sample(plan, seed, size, rho, *, area=AREA, kind='two', move=0., split=0):
    """One run: a list of stages (tensions, open counts per batch, batch size)."""
    rng = np.random.default_rng([seed, 700, D.ORDER.index(plan), size, round(1000*rho)])
    d = D.offset(seed)
    curve = D.truth(d, area, kind)
    if plan in DESIGNS:
        out = [stage(rng, curve, np.linspace(*DESIGNS[plan], D.POINTS), np.full(9, 60), size, rho)]
    elif plan == 'broad':
        out = [stage(rng, curve, *D.scan(D.CENTRE, SETTING['broad_half'], D.BUDGET), size, rho)]
    else:
        x, n = D.scan(np.mean(D.PILOT), np.ptp(D.PILOT)/2, SETTING['pilot'])
        first = stage(rng, curve, x, n, size, rho)
        guide = first[1].sum(-1)
        if plan == 'wrong pilot':
            other = D.truth(D.offset(seed+500000), area, kind)
            guide = stage(rng, other, x, n, size, rho)[1].sum(-1)
        centre, half, _ = D.place(x, guide, n, SETTING['logits'])
        x2, n2 = D.scan(centre, half, D.BUDGET-SETTING['pilot'])
        out = [first, stage(rng, D.truth(d+move, area, kind), x2, n2, size, rho)]
    if split:                       # the same records, wrongly labelled as separate batches
        out = [(x, deal(rng, k[:, 0], m, split), split) for x, k, m in out]
    return out


def deal(rng, k, m, split):
    """Deal the records of one real batch into groups of `split` in random order."""
    return np.array([rng.permutation(np.arange(m) < q).reshape(-1, split).sum(1) for q in k])


def flat(stages):
    """Totals per tension: tension, open, records."""
    return (np.concatenate([x for x, _, _ in stages]),
            np.concatenate([k.sum(-1) for _, k, _ in stages]),
            np.concatenate([np.full(len(x), k.shape[-1]*m) for x, k, m in stages]))


# ---- how correlated are the records? ---------------------------------------
def spread(stages):
    """Correlation from the scatter of batches at the same tension.

    Uses no curve. Works on one run or on a stack of runs. Returns the raw
    estimate (NaN when no tension has two batches with mixed records) and the
    effective degrees of freedom.
    """
    between = within = total = square = 0.
    size = {m for _, k, m in stages if k.shape[-1] > 1}
    if not size:
        return np.nan, 0.
    if len(size) > 1:
        raise ValueError('batches of one size only')
    m = size.pop()
    if m < 2:
        return np.nan, 0.
    for _, k, _ in stages:
        J = k.shape[-1]
        if J < 2:
            continue
        p = k.mean(-1)/m
        sb = m*((k/m-p[..., None])**2).sum(-1)
        v = p*(1-p)
        between = between+(sb*J/(J-1)).sum(-1)
        within = within+(J*m*v-sb).sum(-1)
        total = total+(J*v).sum(-1)
        square = square+((J*v)**2/(J-1)).sum(-1)
    with np.errstate(divide='ignore', invalid='ignore'):
        ratio = between*(m-1)/within
        rho = np.where(within > 1e-9, (ratio-1)/(ratio+m-1), np.where(between > 1e-9, 1., np.nan))
        return rho, np.where(square > 0, total**2/np.where(square > 0, square, 1), 0.)


def scatter(x, k, n, f):
    """Correlation from the distance of the points to the fitted two-state curve."""
    p = expit(x*f['area']/D.LOGIT-f['energy'])
    v, S = n*p*(1-p), len(x)
    rho = (((k-n*p)**2).sum()*S/(S-2)-v.sum())/(v*(n-1)).sum()
    return float(np.clip(rho, 0, .99)), v.sum()**2/(v@v)*(S-2)/S


# ---- beta-binomial likelihood ----------------------------------------------
def tally(stages):
    """How many batches at each tension hold more than i open, closed, any records."""
    top = max(m for _, _, m in stages)
    i = np.arange(top)
    up = np.concatenate([(k[..., None] > i).sum(-2) for _, k, _ in stages])
    down = np.concatenate([(m-k[..., None] > i).sum(-2) for _, k, m in stages])
    whole = np.concatenate([np.repeat(k.shape[-1]*(m > i)[None], len(x), 0) for x, k, m in stages])
    return up, down, whole


def loglik(z, up, down, whole, g, slopes=False):
    """Log likelihood per tension at log odds z, without the binomial coefficients.

    g = rho/(1 − rho). At g = 0 this is exactly the independent likelihood.
    """
    i = np.arange(up.shape[-1])
    z = np.asarray(z, float)[..., None]
    p, q = expit(z), expit(-z)
    lp, lq = -np.logaddexp(0, -z), -np.logaddexp(0, z)
    a, b = p+i[1:]*g, q+i[1:]*g
    if g:
        la, lb = np.log(a), np.log(b)
    else:
        la, lb = np.broadcast_to(lp, a.shape), np.broadcast_to(lq, b.shape)
    value = ((up[:, :1]*lp+down[:, :1]*lq)[..., 0]+(up[:, 1:]*la+down[:, 1:]*lb).sum(-1)
             - (whole*np.log1p(i*g)).sum(-1))
    if not slopes:
        return value
    ra = np.concatenate([q, p*q/a if g else np.broadcast_to(q, a.shape)], -1)
    rb = np.concatenate([p, p*q/b if g else np.broadcast_to(p, b.shape)], -1)
    first = (up*ra-down*rb).sum(-1)
    second = (up*(ra*(q-p)-ra**2)-down*(rb*(q-p)+rb**2)).sum(-1)
    return value, first, second


def beta_fit(stages, rho, cut=CUT, f=None):
    """Two-state fit with a stated correlation. Profile interval for the area.

    `f` is the independent-record fit of the same totals, if already made.
    """
    x, k, n = flat(stages)
    f = f or fit(x, k, n)           # the same runs have no finite estimate
    counts = tally(stages)
    g, u, s = rho/(1-rho), (x-x.mean())/np.ptp(x), np.ptp(x)

    def rise(t, U):
        """Climb from t along the columns of U with damped Newton steps."""
        value, d1, d2 = loglik(base+U@t, *counts, g, True)
        for _ in range(100):
            G, H = U.T@d1, -(U.T*d2)@U
            e = np.linalg.eigvalsh(H)
            step = np.linalg.solve(H+max(0, 1e-3*max(1, e[-1])-e[0])*np.eye(len(t)), G)
            if G@step < 1e-13:
                return t, value.sum()
            while True:
                new = loglik(base+U@(t+step), *counts, g, True)
                if new[0].sum() >= value.sum()-1e-11:
                    break
                step = step/2
            t, (value, d1, d2) = t+step, new
        raise RuntimeError('no convergence')

    base, one = np.zeros(len(x)), np.ones((len(x), 1))
    (a, b), best = rise(np.array([f['area']/D.LOGIT*x.mean()-f['energy'], f['area']/D.LOGIT*s]),
                        np.c_[one, u])
    if b <= 0:
        raise ValueError('flat or reversed')

    def cutoff(v):
        nonlocal base
        base = v*u
        tries = np.linspace(-6, 6, 13)+a*min(1, v/b)
        start = tries[np.argmax(loglik(base+tries[:, None], *counts, g).sum(-1))]
        return 2*(best-rise(np.array([start]), one)[1])-cut

    low = 0. if cutoff(0.) <= 0 else brentq(cutoff, 0, b, xtol=1e-7)
    high = 2*b
    while cutoff(high) < 0:
        high *= 2
    high = brentq(cutoff, b, high, xtol=1e-7)
    r = D.LOGIT/s
    return dict(area=b*r, energy=b*x.mean()/s-a, low=low*r, high=high*r, loglik=best)


# ---- replaying the whole plan ----------------------------------------------
def climb(k, n, u, free, a, b):
    """Independent-record maximum for a stack of samples, by damped Newton steps."""
    a, b = a.copy(), b.copy()

    def loss(a, b):
        z = a[:, None]+b[:, None]*u
        return (n*np.logaddexp(0, z)-k*z).sum(1)
    now, go = loss(a, b), np.ones(len(a), bool)
    for _ in range(200):
        p = expit(a[:, None]+b[:, None]*u)
        r, w = k-n*p, n*p*(1-p)
        g0, h00 = r.sum(1), w.sum(1)
        if free:
            g1, h01, h11 = (r*u).sum(1), (w*u).sum(1), (w*u*u).sum(1)
            det = np.maximum(h00*h11-h01**2, 1e-300)
            da, db = (h11*g0-h01*g1)/det, (h00*g1-h01*g0)/det
        else:
            da, db = g0/np.maximum(h00, 1e-300), np.zeros_like(b)
        big = np.maximum(1, np.maximum(abs(da), abs(db))/20)
        da, db = da/big, db/big
        go = np.maximum(abs(da), abs(db)) > 1e-9
        if not go.any():
            return a, b, now
        for _ in range(60):
            new = loss(a+da, b+db)
            bad = new > now+1e-9
            if not bad.any():
                break
            da, db = np.where(bad, da/2, da), np.where(bad, db/2, db)
        a, b, now = a+da, b+db, new
    raise RuntimeError('no convergence')


def many(x, k, n):
    """`fit` for a stack of samples: outcome, intercept, slope and loss."""
    k, n = k.astype(float), np.broadcast_to(n, k.shape).astype(float)
    x = np.broadcast_to(x, k.shape)
    m, s = x.mean(1), np.ptp(x, 1)
    u = (x-m[:, None])/s[:, None]
    K, N = k.sum(1), n.sum(1)
    why = np.full(len(k), '', dtype=object)
    why[np.where(k > 0, x, np.inf).min(1) >= np.where(k < n, x, -np.inf).max(1)] = 'separation'
    why[((k-n*(K/N)[:, None])*u).sum(1) <= 1e-12] = 'flat or reversed'
    why[(K == 0) | (K == N)] = 'saturated'
    a, b, loss = (np.full(len(k), np.nan) for _ in range(3))
    i = why == ''
    if i.any():
        a[i], b[i], loss[i] = climb(k[i], n[i], u[i], True, logit(K[i]/N[i]), np.zeros(i.sum()))
    return why, a, b, loss, u, m, s


def place(x, k, n, logits):
    """`designs.place` for a stack of pilots."""
    why, a, b, _, _, m, s = many(x, k, n)
    X = np.broadcast_to(x, k.shape)
    with np.errstate(invalid='ignore'):
        centre, half = m-a*s/b, logits*s/b
    q = why == 'separation'
    gap = (np.where(k > 0, X, np.inf).min(1)+np.where(k < n, X, -np.inf).max(1))/2
    centre[q], half[q] = gap[q], 1.5
    q = why == 'saturated'
    centre[q], half[q] = np.where(k.sum(1) == 0, x.max(), x.min())[q], 2.
    q = why == 'flat or reversed'
    centre[q], half[q] = (x.min()+x.max())/2, np.ptp(x)/2
    return np.clip(centre, x.min(), x.max()), np.clip(half, .5, 4.)


def replay(rng, stages, f, rho, plan, count=REPLAYS, held=False):
    """Repeat the whole experiment from the fitted curve. 95% point of the scaled
    likelihood ratio at the fitted area. The pilot chooses again in every repeat
    unless the second stage is `held`. A repeat without a fit counts as infinite."""
    line = lambda x: expit(x*f['area']/D.LOGIT-f['energy'])
    again = []
    for i, (x, k, m) in enumerate(stages):
        n = k.shape[-1]*m
        if i and not held and plan == 'two-stage':
            first = again[0]
            centre, half = place(first[0][0], first[1].sum(-1), first[1].shape[-1]*first[2], SETTING['logits'])
            x = centre[:, None]+half[:, None]*np.linspace(-1, 1, D.POINTS)
        else:
            x = np.broadcast_to(x, (count, len(x)))
        again.append((x, batches(rng, line(x), n, m, rho)[0], m))
    x = np.concatenate([q[0] for q in again], 1)
    k = np.concatenate([q[1].sum(-1) for q in again], 1)
    n = np.concatenate([np.full(q[0].shape[1], q[1].shape[-1]*q[2]) for q in again])
    why, a, b, loss, u, _, s = many(x, k, n)
    i = why == ''
    ratio = np.full(count, np.inf)
    if i.any():
        fixed = climb(k[i].astype(float), np.broadcast_to(n, k.shape)[i], u[i], False, a[i], f['area']/D.LOGIT*s[i])[2]
        r = spread(again)[0][i]
        ratio[i] = 2*np.maximum(fixed-loss[i], 0)/(1+(again[-1][2]-1)*np.maximum(np.nan_to_num(r), 0))
    return float(np.sort(ratio)[int(np.ceil(.95*(count+1)))-1])


# ---- one run, every analysis -----------------------------------------------
def analyse(stages, plan, rho, rng, methods=METHODS):
    """Fitted area and interval of each analysis, or the reason there is none."""
    x, k, n = flat(stages)
    if n.sum() != D.BUDGET:
        raise AssertionError('budget')
    out, m = {}, stages[-1][2]
    try:
        f = fit(x, k, n)
    except ValueError as exc:
        return {q: dict(outcome=str(exc)) for q in methods}, None, None
    found, freedom = spread(stages)
    usable = np.isfinite(found) and freedom > 0
    plus = float(max(found, 0)) if usable else None
    for q in methods:
        try:
            if q == 'independent':
                r = f
            elif q == 'known':
                r = beta_fit(stages, rho, f=f) if rho else f
            elif q == 'scatter':
                if stages[-1][1].shape[-1] > 1:
                    raise ValueError('scatter is for one batch per tension')
                guess, free = scatter(x, k, n, f)
                r = beta_fit(stages, guess, fisher.ppf(.95, 1, free), f=f)
            elif not usable:
                raise ValueError('not estimable')
            else:
                swell = 1+(m-1)*plus
                cut = (fisher.ppf(.95, 1, freedom) if q == 'estimated'
                       else replay(rng, stages, f, min(plus, .99), plan, held=q == 'held'))
                if not np.isfinite(cut):
                    raise ValueError('no cutoff')
                r = fit(x, k, n, swell*cut)
            out[q] = dict(outcome='one-sided' if r['low'] == 0 else 'two-sided',
                          **{c: float(r[c]) for c in ('area', 'energy', 'low', 'high')})
        except ValueError as exc:
            if str(exc) not in FAILED:
                raise
            out[q] = dict(outcome=str(exc))
    return out, (float(found) if usable else None), float(freedom)


# ---- cells of the study ----------------------------------------------------
def cells():
    """Every condition: key, first seed, runs and settings."""
    out = []
    for size in SIZES:
        for rho in RHOS:
            for plan in PLANS:
                out.append(dict(key=f'{plan}|{size}|{rho}', case='main', plan=plan, size=size, rho=rho,
                                first=EVAL, runs=RUNS, methods=METHODS[:4] if size else METHODS, how={}))

    def control(case, plan, rho, first=CONTROL, runs=CONTROLS, size=10, methods=METHODS[:4], **how):
        out.append(dict(key=f'{case}|{plan}|{rho}', case=case, plan=plan, size=size, rho=rho,
                        first=first, runs=runs, methods=methods, how=how))
    for rho in (0., .1):
        control('second stage held in the replay', 'two-stage', rho, methods=('replayed', 'held'))
        control("another run's pilot", 'wrong pilot', rho)
        control('midpoint moves 0.5 between stages', 'two-stage', rho, move=.5)
        for plan in ('broad', 'two-stage'):
            control('any current counts as open', plan, rho, kind='any')
            control('zero area', plan, rho, first=NULL, runs=RUNS, area=0.)
    for plan in ('broad', 'two-stage'):
        control('only full current counts', plan, .1, kind='full')
        control('half the area', plan, .1, area=AREA/2)
        control('twice the area', plan, .1, area=2*AREA)
        for rho in (.02, .1):
            control('one batch labelled as several', plan, rho, size=0, split=10)
    return out


def one(cell, seed):
    how, area = cell['how'], cell['how'].get('area', AREA)
    stages = sample(cell['plan'], seed, cell['size'], cell['rho'], **how)
    rng = np.random.default_rng([seed, 701, D.ORDER.index(cell['plan']), cell['size'], round(1000*cell['rho'])])
    fits, found, freedom = analyse(stages, cell['plan'], cell['rho'], rng, cell['methods'])
    row = dict(seed=seed, offset=float(D.offset(seed)), found=found, freedom=freedom, fits=fits)
    if how.get('kind', 'two') != 'two':
        x, _, n = flat(stages)
        row['target'] = float(D.project(x, n, D.truth(row['offset'], area, how['kind'])))
    return row


def collect(cell, count, store):
    """All runs of a cell, in chunks that survive an interruption."""
    rows = []
    for a in range(0, count, CHUNK):
        b = min(count, a+CHUNK)
        name = store/f"{cell['key'].replace('|', '_').replace(' ', '-')}_{cell['first']+a}_{cell['first']+b}.json"
        if not name.exists():
            part = [one(cell, cell['first']+i) for i in range(a, b)]
            name.with_suffix('.part').write_text(json.dumps(part, allow_nan=False))
            os.replace(name.with_suffix('.part'), name)
        rows += json.loads(name.read_text())
    return rows


# ---- summaries -------------------------------------------------------------
def verdict(s):
    """Decision for one analysis in one condition. Coverage first, width later."""
    if s['reasons'].get('not estimable') and s['failure']['count'] == s['runs']:
        return 'not estimable'
    if s['failure']['share'] > .05:
        return 'too many failures'
    c = s['coverage']
    if c['high'] < .95:
        return 'undercoverage'
    if c['low'] > .95:
        return 'too conservative'
    return 'passes' if c['share'] >= .93 else 'unresolved'


def span(w, q=.9):
    """Exact 95% interval for a quantile, from order statistics. None is infinite."""
    s, n = np.sort(w), len(w)
    low, high = int(binom.ppf(.025, n, q)), int(binom.ppf(.975, n, q))+1
    return [D.finite(s[low-1]) if low else 0., D.finite(s[high-1]) if high <= n else None]


def view(rows, method):
    """Rows of one analysis in the form used by `designs`."""
    blank = dict(area=None, low=None, high=None)
    return [dict(seed=r['seed'], target=r.get('target'), **{**blank, **r['fits'][method]}) for r in rows]


def summarize(rows, method, area=AREA):
    """Shares over all runs of one analysis.

    With a `target` in the rows the two-state curve is wrong. Coverage and bias
    then refer to the fitted projection of each run and no interval is recommended.
    """
    rows = view(rows, method)
    good = [r for r in rows if r['area'] is not None]
    lost = [r['outcome'] for r in rows if r['area'] is None]
    if set(lost)-set(FAILED):
        raise RuntimeError(f'unexpected outcome {set(lost)}')
    w, N = D.widths(rows), len(rows)
    misfit = rows[0]['target'] is not None
    goal = lambda r: r['target'] if misfit else area
    inside = lambda t: sum(r['low'] <= t(r) <= r['high'] for r in good)
    out = dict(runs=N, failure=D.rate(len(lost), N), reasons={q: lost.count(q) for q in FAILED if q in lost},
               coverage=D.rate(inside(goal), N), coverage_fitted=D.rate(inside(goal), len(good)),
               too_high=sum(r['low'] > goal(r) for r in good), too_low=sum(r['high'] < goal(r) for r in good),
               excludes_zero=D.rate(sum(r['low'] > 0 for r in good), N),
               width_nm2={f'q{round(100*q)}': D.finite(D.quantile(w, q)) for q in (.5, .9)}, bias_nm2=None)
    out['width_nm2']['q90_interval'] = span(w)
    if good:
        e = np.array([r['area']-goal(r) for r in good])
        out['bias_nm2'] = dict(mean=e.mean(), median=float(np.median(e)), of=len(e),
                               se=e.std(ddof=1)/len(e)**.5 if len(e) > 1 else None)
    if misfit:
        t = np.array([r['target'] for r in rows])
        out['target_nm2'] = dict(mean=t.mean(), q05=np.quantile(t, .05), q95=np.quantile(t, .95))
        out['coverage_two_state_area'] = D.rate(inside(lambda r: area), N)
    out['verdict'] = 'misspecified' if misfit else verdict(out)
    return out


def example(cell, rows, keep):
    """The counts of one saved run with every analysis of it."""
    r = rows[keep]
    stages = sample(cell['plan'], r['seed'], cell['size'], cell['rho'], **cell['how'])
    return dict(seed=r['seed'], midpoint=D.CENTRE+r['offset'], correlation=r['found'], freedom=r['freedom'],
                stages=[dict(tension=x.tolist(), batch=m, open=k.tolist()) for x, k, m in stages], fits=r['fits'])


def pick(cell, rows):
    """First run, first interval that misses and first run without an estimate."""
    use = 'estimated' if cell['size'] else 'independent'
    v = view(rows, use)
    find = lambda ok: next((i for i, r in enumerate(v) if ok(r)), None)
    chosen = dict(first=0, miss=find(lambda r: r['area'] is not None and not r['low'] <= AREA <= r['high']),
                  failed=next((i for i, r in enumerate(view(rows, 'independent')) if r['area'] is None), None))
    return {q: None if i is None else example(cell, rows, i) for q, i in chosen.items()}


def archive():
    """Recount the earlier stress result from its seeds."""
    setting = json.loads((Path(__file__).parent/D.OUT/'results.json').read_text())['setting']
    out = {}
    for plan in ('broad', 'two-stage'):
        hit = made = 0
        for seed in range(D.STRESS, D.STRESS+1000):
            r = D.one((plan, seed, setting, dict(together=.1)))
            made += r['area'] is not None
            hit += bool(r['area'] is not None and r['low'] <= AREA <= r['high'])
        out[plan] = dict(covered=hit, fitted=made, runs=1000)
    return out


def digest():
    here = Path(__file__).parent
    return hashlib.sha256(b''.join((here/q).read_bytes() for q in ('gate.py', 'designs.py', 'batches.py'))).hexdigest()


def study(out=OUT, scale=1.):
    store = Path('local/chunks')/digest()[:16]
    store.mkdir(parents=True, exist_ok=True)
    out.mkdir(parents=True, exist_ok=True)
    data = dict(source='simulated', budget=D.BUDGET, area_nm2=AREA, offset_mN_m=[-2, 2], setting=SETTING,
                replays=REPLAYS, seeds=dict(evaluation=EVAL, controls=CONTROL, zero_area=NULL, bootstrap=BOOT),
                archive=archive(), main=[], controls=[])
    examples, lines = {}, io.StringIO()
    w = csv.writer(lines, lineterminator='\n')
    w.writerow(['condition', 'plan', 'batch_size', 'correlation', 'seed', 'offset_mN_m', 'found_correlation',
                'freedom', 'target_nm2']
               + [f'{m}_{c}' for m in COLUMNS for c in ('outcome', 'area_nm2', 'low_nm2', 'high_nm2')])
    show = lambda v: '' if v is None else f'{v:.6g}'
    kept = {}
    for cell in cells():
        rows = collect(cell, max(20, int(cell['runs']*scale)), store)
        area = cell['how'].get('area', AREA)
        use = cell['methods']
        part = dict(condition=cell['case'], plan=cell['plan'], batch_size=cell['size'], correlation=cell['rho'],
                    true_area_nm2=area, analyses={m: summarize(rows, m, area) for m in use})
        found = [r['found'] for r in rows if r['found'] is not None]
        part['found_correlation'] = dict(of=len(found), mean=float(np.mean(found)) if found else None,
                                         q05=float(np.quantile(found, .05)) if found else None,
                                         q95=float(np.quantile(found, .95)) if found else None)
        data['main' if cell['case'] == 'main' else 'controls'].append(part)
        if cell['case'] == 'main':
            examples[cell['key']] = pick(cell, rows)
            kept[cell['key']] = rows
        for r in rows:
            row = [cell['case'], cell['plan'], cell['size'], cell['rho'], r['seed'], f"{r['offset']:.5f}",
                   show(r['found']), show(r['freedom']), show(r.get('target'))]
            for m in COLUMNS:
                f = r['fits'].get(m, {})
                row += [f.get('outcome', ''), *(show(f.get(c)) for c in ('area', 'low', 'high'))]
            w.writerow(row)
        print(cell['key'], {m: (s['coverage']['count'], s['runs'], s['verdict']) for m, s in part['analyses'].items()}, flush=True)
    # Width is compared only where both plans pass on coverage and failures.
    data['width'] = []
    look = {(p['plan'], p['batch_size'], p['correlation']): p['analyses'] for p in data['main']}
    for size in SIZES:
        for rho in RHOS:
            for m in look['broad', size, rho]:
                pair = [look[p, size, rho][m]['verdict'] for p in ('two-stage', 'broad')]
                row = dict(batch_size=size, correlation=rho, analysis=m, compared=pair == ['passes']*2)
                if row['compared']:
                    row['two_stage_minus_broad'] = D.contrast(*(view(kept[f'{p}|{size}|{rho}'], m)
                                                                for p in ('two-stage', 'broad')), seed=BOOT)
                data['width'].append(row)
    (out/'results.json').write_text(json.dumps(data, indent=1, allow_nan=False)+'\n')
    (out/'examples.json').write_text(json.dumps(examples, separators=(',', ':'), allow_nan=False)+'\n')
    with open(out/'runs.csv.gz', 'wb') as raw, gzip.GzipFile('', 'wb', 9, raw, mtime=0) as z:
        z.write(lines.getvalue().encode())
    return data


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out', type=Path, default=OUT)
    p.add_argument('--scale', type=float, default=1., help='fraction of the runs, 0.02 for a quick look')
    p.add_argument('--archive', action='store_true', help='recount the earlier correlated result and stop')
    a = p.parse_args()
    if a.archive:
        for plan, r in archive().items():
            print(f"{plan}: {r['covered']} of {r['runs']} intervals contain the true area, {r['fitted']} runs fitted")
    else:
        study(a.out, a.scale)
