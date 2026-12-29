"""Recompute the headline coverages of the test with separate code and new random numbers.

Nothing is imported from the study. Coverage is tested directly: the interval
holds the true area exactly when the likelihood ratio at that area is below the
cutoff, so no interval end has to be solved for. Simulated data.
"""
import json
from pathlib import Path
import numpy as np

AREA, KT = 8.284, 1.380649e-23*300/1e-21      # nm2 and kBT in mN/m nm2
RUNS, REPEATS = 2000, 199


def logistic(z):
    return 1/(1+np.exp(-np.clip(z, -35, 35)))


def fit(x, k, n, slope=None):
    """Newton fits of logit p = a + b (x - 10), one per row. Returns a, b, loss."""
    u = x-10
    a, b = np.zeros(len(k)), np.full(len(k), 1. if slope is None else slope)

    def loss(a, b):
        z = a[:, None]+b[:, None]*u
        return (n*np.logaddexp(0, z)-k*z).sum(1)
    now = loss(a, b)
    for _ in range(60):
        p = logistic(a[:, None]+b[:, None]*u)
        r, w = k-n*p, n*p*(1-p)+1e-12
        g0, h00 = r.sum(1), w.sum(1)
        if slope is None:
            g1, h01, h11 = (r*u).sum(1), (w*u).sum(1), (w*u*u).sum(1)
            det = h00*h11-h01**2+1e-12
            da, db = (h11*g0-h01*g1)/det, (h00*g1-h01*g0)/det
        else:
            da, db = g0/h00, 0*g0
        step = 1/np.maximum(1, np.maximum(abs(da), abs(db)))
        for _ in range(30):
            worse = loss(a+step*da, b+step*db) > now+1e-10
            if not worse.any():
                break
            step = np.where(worse, step/2, step)
        a, b = a+step*da, b+step*db
        now = loss(a, b)
    return a, b, now


def dispersion(stages):
    """Pooled correlation of two records of a batch, from batches at one tension."""
    top = bottom = 0.
    for _, k, m in stages:
        J = k.shape[-1]
        if J < 2:                       # one batch says nothing about the scatter
            continue
        mean = k.mean(-1)/m
        between = m*((k/m-mean[..., None])**2).sum(-1)/(J-1)
        within = (J*m*mean*(1-mean)-m*((k/m-mean[..., None])**2).sum(-1))/(J*(m-1))
        top, bottom = top+(between*J).sum(-1), bottom+(within*J).sum(-1)
    ratio = top/np.maximum(bottom, 1e-12)
    return np.maximum((ratio-1)/(ratio+stages[0][2]-1), 0)


def markov(rng, p, m, r):
    y = np.empty(p.shape+(m,), bool)
    y[..., 0] = rng.random(p.shape) < p
    for j in range(1, m):
        y[..., j] = rng.random(p.shape) < np.where(y[..., j-1], p+r*(1-p), p*(1-r))
    return y.sum(-1)


def records(rng, cond, x, middle, m, J, memory):
    """Open counts (tensions, batches) of one stage of a test condition."""
    if cond == 'C3':
        return markov(rng, np.repeat(logistic((x-middle)*AREA/KT)[:, None], J, 1), m, .43)
    u = np.empty(len(x)*J)
    for i in range(len(u)):
        last = u[i-1] if i else memory.get('u')
        u[i] = rng.standard_normal() if last is None else .87*last+(1-.87**2)**.5*rng.standard_normal()
    memory['u'] = u[-1]
    wander = .83*u.reshape(J, len(x)).T
    return rng.binomial(m, logistic((x[:, None]-middle-wander)*AREA/KT))


def experiment(plan, draw):
    """Stages of one plan. `draw(x, J, stage)` gives counts of batches of 10."""
    if plan == 'broad':
        x = np.linspace(7, 13, 9)
        return [(x, draw(x, 6, 0), 10)]
    x = np.linspace(6, 14, 9)
    k = draw(x, 1, 0)
    total = k.sum(-1)
    a, b, _ = fit(x, np.atleast_2d(total), 10)
    opened, closed = np.atleast_2d(total) > 0, np.atleast_2d(total) < 10
    low = np.where(opened, x, np.inf).min(1)
    high = np.where(closed, x, -np.inf).max(1)
    rising = ((np.atleast_2d(total)-np.atleast_2d(total).mean(1)[:, None])*(x-10)).sum(1) > 1e-9
    with np.errstate(divide='ignore', invalid='ignore'):
        centre, half = 10-a/b, 4/b
    # The same rules as the study for a pilot without a finite positive fit.
    split = rising & (low >= high)
    centre, half = np.where(split, (low+high)/2, centre), np.where(split, 1.5, half)
    none, all_ = ~opened.any(1), ~closed.any(1)
    centre = np.where(none, 14, np.where(all_, 6, centre))
    half = np.where(none | all_, 2, half)
    flat = ~rising & ~none & ~all_
    centre, half = np.where(flat, 10, centre), np.where(flat, 4, half)
    centre, half = np.clip(centre, 6, 14), np.clip(half, .5, 4)
    x2 = centre[:, None]+half[:, None]*np.linspace(-1, 1, 9)
    if k.ndim == 2:
        x2 = x2[0]
    return [(x, k, 10), (x2, draw(x2, 5, 1), 10)]


def pooled(stages):
    shape = stages[-1][1].shape[:-2]+(-1,)
    x = np.concatenate([np.broadcast_to(x, k.shape[:-1]) for x, k, _ in stages], -1)
    k = np.concatenate([k.sum(-1) for _, k, _ in stages], -1).reshape(shape)
    n = np.concatenate([np.full(k_.shape[:-1], k_.shape[-1]*m) for _, k_, m in stages], -1)
    return np.atleast_2d(x), np.atleast_2d(k), np.atleast_2d(n)


def run(cond, plan, seed):
    """Whether each analysis holds the true area in one new run."""
    rng = np.random.default_rng([2718, int(cond[1]), len(plan), seed])
    middle, memory = 10+rng.uniform(-2, 2), {}
    stages = experiment(plan, lambda x, J, s: records(rng, cond, x, middle, 10, J, memory))
    x, k, n = pooled(stages)
    a, b, best = fit(x, k, n)
    if not b[0] > 0:
        return False, False
    ratio = 2*(fit(x, k, n, AREA/KT)[2]-best)[0]
    rho = float(dispersion(stages))

    def again(xx, J, s):
        xx = np.broadcast_to(xx, (REPEATS, 9))
        p = logistic(a[0]+b[0]*(xx-10))
        q = np.repeat(p[..., None], J, -1)
        if rho > 0:
            t = 1/min(rho, .99)-1
            q = np.clip(q, 1e-12, 1-1e-12)
            q = rng.beta(q*t, (1-q)*t)
        return rng.binomial(10, q)
    repeats = experiment(plan, again)
    X, K, N = pooled(repeats)
    if len(X) == 1:
        X = np.broadcast_to(X, K.shape)
    _, slope, low = fit(X, K, N)
    values = 2*(fit(X, K, N, b[0])[2]-low)/(1+9*dispersion(repeats))
    lost = (~(slope > 0)) | (K.sum(1) == 0) | (K.sum(1) == N.sum(1))
    values = np.sort(np.where(lost, np.inf, values))
    cut = values[int(np.ceil(.95*(REPEATS+1)))-1]
    return bool(ratio <= 3.841458820694124), bool(ratio <= (1+9*rho)*cut)


if __name__ == '__main__':
    saved = json.loads((Path(__file__).parent/'dependence/results.json').read_text())
    saved = {c['id']: c for c in saved['conditions']}
    out = []
    for cond in ('C3', 'C7'):
        for plan in ('broad', 'two-stage'):
            held = np.array([run(cond, plan, s) for s in range(RUNS)]).sum(0)
            for name, count in zip(('independent', 'replayed'), held):
                study = saved[cond]['plans'][plan]['analyses'][name]['coverage']
                p, q = count/RUNS, study['share']
                se = (p*(1-p)/RUNS+q*(1-q)/study['of'])**.5
                out.append(dict(condition=cond, plan=plan, analysis=name, runs=RUNS, covered=int(count),
                                study_share=q, difference=p-q, difference_in_se=(p-q)/se))
                print(cond, plan, name, f'{100*p:.1f}% against {100*q:.1f}% ({(p-q)/se:+.1f} SE)', flush=True)
    (Path(__file__).parent/'dependence/independent.json').write_text(json.dumps(out, indent=1)+'\n')
