"""Exploratory, made after C7 was seen: how much of its bias does the wander alone explain?

The midpoint of C7 moves with standard deviation 0.83 mN/m. The open probability
averaged over that movement is flatter than the curve at rest. This fits the
two-state curve to the averaged probability at the tensions of the broad scan,
with no sampling noise. It does not include the estimator's small-sample bias.
"""
import numpy as np
import designs as D
from gate import AREA


def averaged(curve, sd=.83, points=81):
    z, w = np.polynomial.hermite_e.hermegauss(points)
    return lambda x: (w/w.sum())@curve(np.asarray(x)[None]-sd*z[:, None])


def projected(offset=0., area=AREA):
    x, n = D.scan(D.CENTRE, 3., D.BUDGET)
    return float(D.project(x, n, averaged(D.truth(offset, area))))


if __name__ == '__main__':
    for offset in (-2., -1., 0., 1., 2.):
        print(f'midpoint {10+offset:g} mN/m: the averaged curve fits an area of {projected(offset):.2f} nm2, not {AREA:.2f}')
