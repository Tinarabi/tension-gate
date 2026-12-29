"""Generators of the test conditions, one for each formula in dependence/settings.json.

Each returns open counts of shape (tensions, batches). `curve` is the two-state
open probability of the run, p(x). Batches are the units the analysis is told
are independent; only condition C7 breaks that.
"""
import numpy as np
from scipy.special import ndtri
from phase4 import chain


def latent(rng, rows, length, phi):
    """Stationary unit-variance Gaussian AR(1) chains, one per row."""
    y = rng.standard_normal((rows, length))
    for j in range(1, length):
        y[:, j] = phi*y[:, j-1]+(1-phi**2)**.5*y[:, j]
    return y


def sample(cond, rng, curve, x, n, size, stage, memory):
    c, a, J = cond['id'], cond['parameters'], n//size
    p = np.repeat(curve(x), J)                 # one entry per batch, tension by tension
    rows = len(p)
    if c == 'C1':
        k = rng.binomial(size, p)
    elif c in ('C2', 'C3', 'C5'):
        # Negative correlation is limited by the odds of the rarer state.
        q = np.clip(p, 1e-12, 1-1e-12)
        r = np.maximum(a['r'], -np.minimum(q/(1-q), (1-q)/q))
        k = chain(rng, p, size, r).sum(1)
    elif c == 'C4':
        k = (latent(rng, rows, size, a['phi']) < ndtri(p)[:, None]).sum(1)
    elif c == 'C6':
        y = (a['w']**.5*latent(rng, rows, size, a['phi_slow'])
             + (1-a['w'])**.5*latent(rng, rows, size, a['phi_fast']))
        k = (y < ndtri(p)[:, None]).sum(1)
    elif c == 'C7':
        # One batch per tension in turn, J rounds. The midpoint wanders from batch
        # to batch and carries over into the next stage.
        u = rng.standard_normal(len(x)*J)
        if 'last' in memory:
            u[0] = a['psi']*memory['last']+(1-a['psi']**2)**.5*u[0]
        for i in range(1, len(u)):
            u[i] = a['psi']*u[i-1]+(1-a['psi']**2)**.5*u[i]
        memory['last'] = u[-1]
        shift = a['s']*u.reshape(J, len(x)).T
        return rng.binomial(size, curve(x[:, None]-shift))
    else:
        raise ValueError(f'no generator for condition {c}')
    return k.reshape(len(x), J)
