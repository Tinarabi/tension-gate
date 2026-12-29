"""Simulated equilibrium counts. Tension in mN/m, area in nm², energy in kBT."""
import numpy as np
from scipy.special import expit
from scipy.optimize import brentq

UNIT = 1e-21
KBT = 1.380649e-23*300
AREA, ENERGY = 2*KBT/UNIT, 20.
CUT = 3.841458820694124            # 95% point of chi-square with one degree of freedom
DESIGNS = dict(span=(7.5,12.5),below=(6,8.3),above=(11.7,14),narrow=(9.92,10.08))


def prob(x,a=AREA,g=ENERGY):
    return expit(np.asarray(x)*a*UNIT/KBT-g)


def observe(design,seed,substate=False):
    x = np.linspace(*DESIGNS[design],9)
    n = np.full(x.shape,60)
    p = prob(x)
    if substate:
        p = expit(np.logaddexp(x*2-20,x*.5-4.5))
    return x,np.random.default_rng(seed).binomial(n,p),n


def nll(x,k,n,a,g):
    z = x*a*UNIT/KBT-g
    return np.sum(k*np.logaddexp(0,-z)+(n-k)*np.logaddexp(0,z),axis=-1)


def fit(x,k,n,cut=CUT):
    x,k,n = [np.asarray(v,dtype=float) for v in (x,k,n)]
    if (x.ndim!=1 or not x.size or x.shape!=k.shape or x.shape!=n.shape
            or not np.isfinite([x,k,n]).all() or np.any(x<0) or np.any(n<=0)
            or np.any(k<0) or np.any(k>n) or np.any(n%1) or np.any(k%1)):
        raise ValueError('invalid counts or tensions')
    if not np.ptp(x):
        raise ValueError('one tension')
    if k.sum()==0 or k.sum()==n.sum():
        raise ValueError('saturated')
    u = (x-x.mean())/np.ptp(x)
    if (k-n*(k.sum()/n.sum()))@u <= 1e-12:
        raise ValueError('flat or reversed')
    if x[k>0].min() >= x[k<n].max():
        raise ValueError('separation')
    # Parameter b is logit change across the scan. Solve the nuisance
    # intercept score first, then the profiled slope score.
    def intercept(b):
        z = b*u
        return brentq(lambda a:n@expit(z+a)-k.sum(),-z.max()-50,50-z.min())

    def score(b):
        return (n*expit(b*u+intercept(b))-k)@u

    def grow(fun,start):
        end = max(1.,2*start)
        while fun(end)<0:
            end *= 2
            if end>1e6:
                raise ValueError('unstable bracket')
        return end

    b = brentq(score,0,grow(score,0))
    scale = KBT/UNIT/np.ptp(x)
    a = b*scale
    g = b*x.mean()/np.ptp(x)-intercept(b)
    loss = nll(x,k,n,a,g)

    def cutoff(v):
        z = v*u+intercept(v)
        dev = np.sum(k*np.logaddexp(0,-z)+(n-k)*np.logaddexp(0,z))
        return 2*(dev-loss)-cut

    low = 0. if cutoff(0)<=0 else brentq(cutoff,0,b)
    high = brentq(cutoff,b,grow(cutoff,b))
    p = prob(x,a,g)
    d = n*p*(1-p)
    corr = -(d@x)/np.sqrt(d.sum()*(d@x**2))
    dev = 2*(loss-nll_saturated(k,n))
    if abs(score(b))>1e-7 or abs(n@p-k.sum())>1e-7 or not np.isfinite(corr):
        raise ValueError('failed score check')
    return dict(area=a,energy=g,loss=loss,low=low*scale,high=high*scale,
                slope_intercept_corr=corr,deviance=dev,score_abs=abs(score(b)),
                near_saturation=bool(min(p.min(),1-p.max())<.001))


def nll_saturated(k,n):
    from scipy.special import xlogy
    return -np.sum(xlogy(k,k/n)+xlogy(n-k,1-k/n))


if __name__ == '__main__':
    for name in DESIGNS:
        try:
            print(name, fit(*observe(name,0)))
        except ValueError as exc:
            print(name, exc)
