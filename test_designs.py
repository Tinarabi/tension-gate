"""Checks for the sampling plans. References here share no code with `fit`."""
import csv
import json
import unittest
from pathlib import Path
import numpy as np
from scipy.optimize import linprog, minimize_scalar
from scipy.stats import binom
from gate import AREA, DESIGNS, ENERGY, KBT, UNIT, fit, observe
import designs as D

SETTING = dict(broad_half=3., pilot=180, logits=3.)
LOGIT = KBT/UNIT


def loss(b, c, x, k, n):
    z = b*x+c
    return np.sum(n*np.logaddexp(0, z)-k*z)


def newton(x, k, n):
    """Logistic regression on tension centred by hand, by damped Newton steps."""
    m = x.mean()
    y = x-m
    t = np.zeros(2)
    X = np.c_[y, np.ones_like(y)]
    for _ in range(200):
        p = 1/(1+np.exp(-X@t))
        step = np.linalg.solve(X.T@(X*(n*p*(1-p))[:, None]), X.T@(k-n*p))
        while loss(*(t+step), y, k, n) > loss(*t, y, k, n)+1e-9:
            step /= 2
        t += step
        if abs(step).max() < 1e-12:
            break
    return t, m


def endpoint_rise(area, x, k, n):
    """Loss above the minimum when the area is held fixed, by golden section."""
    t, m = newton(x, k, n)
    y, b = x-m, area/LOGIT
    s = minimize_scalar(lambda c: loss(b, c, y, k, n), bracket=(t[1]-2, t[1]+2), options=dict(xtol=1e-10))
    return s.fun-loss(*t, y, k, n)


def finite_maximum(x, k, n):
    """No line separates open from closed records, decided by a linear program."""
    rows = [[-v, -1.] for v, q in zip(x-x.mean(), k) if q > 0]
    rows += [[v, 1.] for v, q in zip(x-x.mean(), n-k) if q > 0]
    A = np.array(rows)
    s = linprog(A.sum(0), A_ub=A, b_ub=np.zeros(len(A)), bounds=[(-1, 1)]*2)
    return s.fun > -1e-9


class Reference(unittest.TestCase):
    def samples(self, count=40):
        for name in D.ORDER:
            for seed in range(70000, 70000+count):
                x, k, n, _ = D.sample(name, seed, SETTING)
                yield name, x, k, n

    def test_every_fit_and_failure(self):
        seen = {}
        for name, x, k, n in self.samples():
            try:
                f = fit(x, k, n)
            except ValueError as exc:
                why = str(exc)
                if why == 'flat or reversed':
                    self.assertLessEqual(newton(x, k, n)[0][0], 1e-9)
                else:
                    self.assertFalse(finite_maximum(x, k, n))
                seen[why] = seen.get(why, 0)+1
                continue
            self.assertTrue(finite_maximum(x, k, n))
            t, m = newton(x, k, n)
            self.assertAlmostEqual(t[0]*LOGIT/f['area'], 1, delta=1e-6)
            for end in ('low', 'high'):
                rise = endpoint_rise(f[end], x, k, n)
                if end == 'low' and f['low'] == 0:
                    self.assertLessEqual(rise, 1.92073)
                    seen['one-sided'] = seen.get('one-sided', 0)+1
                else:
                    self.assertAlmostEqual(rise, 1.920729, delta=1e-5)
        # All branches above must really have been exercised.
        for why in ('separation', 'flat or reversed', 'one-sided'):
            self.assertGreater(seen.get(why, 0), 0, why)

    def test_correlation_sign(self):
        x, k, n = observe('span', 0)
        f = fit(x, k, n)
        # Curvature in the plotted pair (area, zero-tension energy), by differences.
        g = lambda a, e: loss(a/LOGIT, -e, x, k, n)
        a, e, h = f['area'], f['energy'], 1e-3
        aa = (g(a+h, e)-2*g(a, e)+g(a-h, e))/h**2
        ee = (g(a, e+h)-2*g(a, e)+g(a, e-h))/h**2
        ae = (g(a+h, e+h)-g(a+h, e-h)-g(a-h, e+h)+g(a-h, e-h))/(4*h*h)
        plotted = np.linalg.inv([[aa, ae], [ae, ee]])
        r = plotted[0, 1]/np.sqrt(plotted[0, 0]*plotted[1, 1])
        self.assertAlmostEqual(r, -f['slope_intercept_corr'], delta=1e-4)
        self.assertGreater(r, 0)
        fits = [fit(*observe('span', s)) for s in range(70000, 70100)]
        self.assertGreater(np.corrcoef([q['area'] for q in fits], [q['energy'] for q in fits])[0, 1], .98)


class Plans(unittest.TestCase):
    def test_same_budget(self):
        for size in (90, 180, 270):
            for name in D.ORDER:
                for reach in (.5, 4.):
                    x, k, n, _ = D.sample(name, 70001, {**SETTING, 'pilot': size}, reach=reach)
                    self.assertEqual(n.sum(), 540)
                    self.assertTrue((k <= n).all() and (x >= 0).all())

    def test_stored_scans_unchanged(self):
        for name, (a, b) in DESIGNS.items():
            x, k, n, _ = D.sample(name, 70001, SETTING)
            np.testing.assert_array_equal(x, np.linspace(a, b, 9))
            np.testing.assert_array_equal(n, 60)

    def test_pilot_sees_counts_only(self):
        # The placement may depend on pilot counts, never on the hidden midpoint.
        x, n = D.scan(10, 4, 180)
        k = np.array([0, 0, 1, 3, 10, 17, 19, 20, 20])
        self.assertEqual(D.place(x, k, n, 3.), D.place(x.copy(), k.copy(), n.copy(), 3.))
        centre, half, why = D.place(x, k, n, 3.)
        self.assertEqual(why, 'fit')
        self.assertAlmostEqual(centre, 10, delta=1e-9)      # symmetric counts
        self.assertAlmostEqual(half*newton(x, k, n)[0][0], 3, places=6)
        # Fixed plans keep their tensions whatever the midpoint does.
        for name in ('span', 'broad'):
            self.assertEqual(len({tuple(D.sample(name, s, SETTING)[0]) for s in range(70000, 70010)}), 1)
        self.assertGreater(len({tuple(D.sample('two-stage', s, SETTING)[0]) for s in range(70000, 70010)}), 5)

    def test_pilot_fallbacks(self):
        x, n = D.scan(10, 4, 90)
        self.assertEqual(D.place(x, np.zeros(9), n, 3.), (14., 2., 'saturated'))
        self.assertEqual(D.place(x, n, n, 3.), (6., 2., 'saturated'))
        self.assertEqual(D.place(x, np.where(x > 9.5, 10, 0), n, 3.), (9.5, 1.5, 'separation'))
        self.assertEqual(D.place(x, np.full(9, 5), n, 3.), (10., 4., 'flat or reversed'))
        with self.assertRaisesRegex(ValueError, 'invalid'):
            D.place(x, np.full(9, 11), n, 3.)

    def test_correlated_records(self):
        # Beta-binomial variance: n p (1 − p) (1 + (n − 1) ρ)
        for rho in (0, .1):
            k = D.draw(np.random.default_rng(4), lambda x: np.full(len(x), .3), np.zeros(100000), 60, rho)
            self.assertAlmostEqual(k.mean()/18, 1, delta=.01)
            self.assertAlmostEqual(k.var()/(12.6*(1+59*rho)), 1, delta=.03)

    def test_midpoint_moves_after_the_pilot(self):
        for seed in range(70000, 70010):
            a = D.sample('two-stage', seed, SETTING)
            b = D.sample('two-stage', seed, SETTING, move=4.)
            np.testing.assert_array_equal(a[0], b[0])
            np.testing.assert_array_equal(a[1][:9], b[1][:9])
            self.assertLess(b[1][9:].sum(), a[1][9:].sum())

    def test_seeds_do_not_overlap(self):
        blocks = sorted([(D.TUNE, 300), (D.EVAL, 2000), (D.STRESS, 1000), (D.MISFIT, 1000),
                         (D.CLASH, 1000), (D.GRID, 300), (D.ZERO, 10000)])
        for (a, n), (b, _) in zip(blocks, blocks[1:]):
            self.assertLessEqual(a+n, b)

    def test_bad_plan(self):
        for args in ((10, 1, 541), (1, 2, 540)):
            with self.assertRaises(ValueError):
                D.scan(*args)
        with self.assertRaises(ValueError):
            D.truth(kind='four')


class Accounting(unittest.TestCase):
    def rows(self):
        fail = dict(area=None, low=None, high=None, pilot='')
        hit = dict(area=8., low=7., high=9., deviance=1., dof=7, pilot='')
        return ([dict(outcome='separation', **fail)]*2+[dict(outcome='two-sided', **hit)]*7
                + [dict(outcome='one-sided', **{**hit, 'low': 0., 'high': 5.})])

    def test_failures_stay_in_the_denominator(self):
        s = D.summarize(self.rows())
        self.assertEqual((s['failure']['count'], s['failure']['of']), (2, 10))
        self.assertEqual(s['coverage_all']['share'], .7)
        self.assertEqual(s['coverage_fitted']['share'], 7/8)
        self.assertEqual(s['one_sided']['count'], 1)
        self.assertEqual(s['width_all_nm2'], dict(q50=2., q90=None))   # nine in ten is out of reach

    def test_nothing_fitted_is_undefined(self):
        s = D.summarize(self.rows()[:2])
        self.assertIsNone(s['coverage_fitted']['share'])
        self.assertIsNone(s['width_fitted_nm2'])
        with self.assertRaises(RuntimeError):
            D.summarize([dict(outcome='crash', area=None)])

    def test_rate(self):
        self.assertAlmostEqual(D.rate(0, 300)['high'], 1-.025**(1/300))
        self.assertEqual(D.rate(5, 5)['high'], 1)

    def test_contrast_detects_and_stays_quiet(self):
        def rows(shift):
            w = np.random.default_rng(3).normal(5, .2, 400)+shift
            return [dict(seed=i, area=8., low=0., high=v) for i, v in enumerate(w)]
        self.assertEqual(D.contrast(rows(0), rows(0))['difference_nm2'], 0)
        self.assertGreater(D.contrast(rows(.5), rows(0))['low'], .4)
        with self.assertRaises(ValueError):
            D.contrast(rows(0), rows(0)[1:])


    def test_contrast_interval_is_95(self):
        # With one plan constant, the resampled quantile has an exact binomial distribution.
        n = 400
        a = [dict(seed=i, area=8., low=0., high=1.+i) for i in range(n)]
        b = [dict(seed=i, area=8., low=0., high=1.) for i in range(n)]
        c = D.contrast(a, b)
        below = binom.sf(int(np.ceil(.9*n))-1, n, np.arange(1, n+1)/n)
        self.assertAlmostEqual(c['low'], np.searchsorted(below, .025), delta=2)
        self.assertAlmostEqual(c['high'], np.searchsorted(below, .975), delta=2)


class WrongModel(unittest.TestCase):
    def test_projection(self):
        x, n = D.scan(10, 2.5, 540)
        self.assertAlmostEqual(D.project(x, n, D.truth()), AREA, places=5)
        # Two tensions fix the line exactly, so the target is the log-odds slope.
        x, n = np.array([9., 11.]), np.array([270, 270])
        p = D.truth(kind='any')(x)
        by_hand = np.diff(np.log(p/(1-p)))[0]/2*LOGIT
        self.assertAlmostEqual(D.project(x, n, D.truth(kind='any')), by_hand, places=5)

    def test_two_scans_of_one_channel_disagree(self):
        # At these tensions the partial state dominates one scan and the full state the other.
        wrong = [D.clash(s) for s in range(70000, 70060)]
        right = [D.clash(s, kind='two') for s in range(70000, 70060)]
        self.assertGreater(wrong[0]['scans'][1]['target'], 2*wrong[0]['scans'][0]['target'])
        self.assertGreater(sum(q['apart'] for q in wrong), 30)
        self.assertLess(sum(q['apart'] for q in right), 5)

    def test_rules_add_up(self):
        x = np.linspace(0, 30, 61)
        w = np.array([np.ones_like(x), np.exp(.5*x-4.5), np.exp(2*x-20)])
        np.testing.assert_allclose(D.truth(kind='full')(x), w[2]/w.sum(0), rtol=1e-12)
        np.testing.assert_allclose(D.truth(kind='any')(x), w[1:].sum(0)/w.sum(0), rtol=1e-12)


class Saved(unittest.TestCase):
    def test_saved_summary_matches_saved_runs(self):
        folder = Path(__file__).parent/'planner'
        data = json.loads((folder/'results.json').read_text())
        with open(folder/'runs.csv') as stream:
            rows = list(csv.DictReader(stream))
        for name, s in data['designs'].items():
            part = [r for r in rows if r['design'] == name]
            self.assertEqual(len(part), s['failure']['of'])
            self.assertEqual(sum(not r['area_nm2'] for r in part), s['failure']['count'])
            w = sorted(float(r['high_nm2'])-float(r['low_nm2']) if r['area_nm2'] else np.inf for r in part)
            q = w[int(np.ceil(.9*len(w)))-1]
            if s['width_all_nm2']['q90'] is None:
                self.assertEqual(q, np.inf)
            else:
                self.assertAlmostEqual(q, s['width_all_nm2']['q90'], delta=1e-4)
        page = (folder/'index.html').read_text()
        grid = (folder/'grid.json').read_text().strip()
        self.assertIn(grid, page)
        self.assertIn(json.dumps(data['designs'], separators=(',', ':')), page)
        # One fitted run of every plan is recomputed from its seed.
        for name in D.ORDER:
            r = next(r for r in rows if r['design'] == name and r['area_nm2'])
            f = D.one((name, int(r['seed']), data['setting'], {}))
            for q, col in (('area', 'area_nm2'), ('low', 'low_nm2'), ('high', 'high_nm2'), ('deviance', 'deviance')):
                self.assertAlmostEqual(f[q], float(r[col]), delta=1e-3)
            two = name in ('two-stage', 'wrong pilot')
            self.assertEqual(f['dof'], 16 if two else 7)    # tensions minus two parameters

    def test_page_is_current(self):
        folder = Path(__file__).parent
        page = (folder/'planner'/'index.html').read_text(encoding='utf8')
        rest = (folder/'planner.in').read_text(encoding='utf8')
        for mark in ('/*GRID*/null', '/*RESULTS*/null'):
            head, rest = rest.split(mark)
            self.assertIn(head, page)
        self.assertIn(rest, page)
        # Each coverage label must show its own number.
        self.assertIn("['Contains the true area, all runs',pc(s.coverage_all)+range(s.coverage_all)]", page)
        self.assertIn("['Contains the true area, fitted runs only',pc(s.coverage_fitted)+range(s.coverage_fitted)]", page)
        self.assertIn('<th>Contains true area, all runs</th><th>Fitted runs only</th>', page)
        self.assertIn('<td>${pc(d[m].coverage_all)}</td><td>${pc(d[m].coverage_fitted)}</td>', page)


if __name__ == '__main__':
    unittest.main()
