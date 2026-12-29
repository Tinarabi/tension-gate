"""Checks for correlated batches. References here share no code with the fits."""
import csv
import gzip
import json
import math
import tempfile
import unittest
from pathlib import Path
import numpy as np
from scipy.integrate import quad
from scipy.optimize import minimize
from scipy.special import expit
from scipy.stats import binomtest, f as fisher
import batches as B
import designs as D
from gate import AREA, CUT, fit

HERE = Path(__file__).parent
LOGIT = D.LOGIT


def mass(k, n, p, rho, q=None):
    """Beta-binomial probability as a product of plain fractions."""
    a, b = p*(1/rho-1), (1-p if q is None else q)*(1/rho-1)
    top = math.prod(a+i for i in range(k))*math.prod(b+i for i in range(n-k))
    return math.comb(n, k)*top/math.prod(a+b+i for i in range(n))


def total(area, energy, stages, rho):
    """Log likelihood of a run, summed batch by batch from `mass`."""
    s = 0.
    for x, k, m in stages:
        for t, row in zip(x, k):
            z = t*area/LOGIT-energy
            p, r = 1/(1+math.exp(-z)), 1/(1+math.exp(z))
            s += sum(math.log(mass(int(q), m, p, rho, r)/math.comb(m, int(q))) for q in row)
    return s


class Likelihood(unittest.TestCase):
    def test_mass_function(self):
        for n, p, rho in ((2, .3, .1), (4, .07, .02), (5, .5, .4), (6, .9, .1)):
            m = [mass(k, n, p, rho) for k in range(n+1)]
            mean = sum(k*v for k, v in enumerate(m))
            var = sum(k*k*v for k, v in enumerate(m))-mean**2
            self.assertAlmostEqual(sum(m), 1, places=12)
            self.assertAlmostEqual(mean, n*p, places=12)
            self.assertAlmostEqual(var, n*p*(1-p)*(1+(n-1)*rho), places=12)
            for k in range(n+1):
                z = np.array([np.log(p/(1-p))])
                ours = B.loglik(z, *B.tally([(z, np.array([[k]]), n)]), rho/(1-rho))[0]
                self.assertAlmostEqual(math.comb(n, k)*math.exp(ours), m[k], places=12)
        # The same number as an integral of binomials over the hidden probability.
        a, b, k, n = 2.7, 6.3, 2, 5         # p = 0.3, correlation 0.1
        beta = math.gamma(a)*math.gamma(b)/math.gamma(a+b)
        value = quad(lambda q: math.comb(n, k)*q**(k+a-1)*(1-q)**(n-k+b-1)/beta, 0, 1, epsabs=1e-13)[0]
        self.assertAlmostEqual(value, mass(k, n, .3, .1), places=10)

    def test_independent_limit(self):
        stages = B.sample('two-stage', 111000, 10, .1)
        x, k, n = B.flat(stages)
        f = fit(x, k, n)
        g = B.beta_fit(stages, 1e-9)
        for q in ('area', 'low', 'high'):
            self.assertAlmostEqual(g[q]/f[q], 1, delta=1e-5)
        z = x*f['area']/LOGIT-f['energy']
        plain = (k*np.log(expit(z))+(n-k)*np.log(expit(-z))).sum()
        self.assertAlmostEqual(B.loglik(z, *B.tally(stages), 0.).sum(), plain, places=8)

    def test_slopes_by_differences(self):
        stages = B.sample('broad', 111001, 10, .1)
        z, t, h = np.linspace(-4, 4, 9), B.tally(stages), 1e-4
        for g in (0., .1):
            v, a, b = B.loglik(z, *t, g, True)
            up, down = B.loglik(z+h, *t, g), B.loglik(z-h, *t, g)
            np.testing.assert_allclose(a, (up-down)/2/h, atol=1e-5)
            np.testing.assert_allclose(b, (up-2*v+down)/h**2, atol=1e-5)

    def test_fit_is_the_global_maximum(self):
        done = 0
        for size in (10, 0):
            for seed in range(111010, 111016):
                for plan in ('broad', 'two-stage'):
                    s = B.sample(plan, seed, size, .1)
                    r = B.beta_fit(s, .1)
                    mid = np.mean(s[-1][0])
                    down = lambda t: -total(t[0], t[0]*t[1]/LOGIT, s, .1)
                    best = min(down((a, c)) for a in np.linspace(2, 30, 15) for c in mid+np.linspace(-3, 3, 13))
                    self.assertGreaterEqual(r['loglik'], -best)
                    self.assertAlmostEqual(total(r['area'], r['energy'], s, .1), r['loglik'], places=7)
                    done += 1
                # The likelihood at each end, best over every midpoint, is 1.92 below the top.
                for end in ('low', 'high'):
                    rest = min((minimize(lambda e: -total(r[end], e[0], s, .1), [r[end]*c/LOGIT], method='Nelder-Mead',
                                         options=dict(xatol=1e-7, fatol=1e-10)).fun for c in mid+np.array([-1.5, 0, 1.5])))
                    self.assertAlmostEqual(r['loglik']+rest, CUT/2, delta=1e-4)
        self.assertEqual(done, 24)


class Sampling(unittest.TestCase):
    def test_every_plan_has_540(self):
        for plan in (*B.PLANS, 'wrong pilot'):
            for size, count in ((5, 108), (10, 54), (0, 9 if plan in ('broad', 'narrow') else 18)):
                s = B.sample(plan, 111020, size, .1)
                self.assertEqual(sum(k.size*m for _, k, m in s), 540)
                self.assertEqual(sum(k.size for _, k, _ in s), count)
                self.assertEqual(B.flat(s)[2].sum(), 540)
                if len(s) == 2:
                    self.assertEqual(s[0][1].size*s[0][2], 90)
        with self.assertRaises(ValueError):
            B.batches(np.random.default_rng(1), np.full(9, .5), 60, 7, .1)
        s = B.sample('broad', 111020, 10, 0.)
        with self.assertRaises(AssertionError):
            B.analyse([(x, k[:, 1:], m) for x, k, m in s], 'broad', 0., None)

    def test_correlation_lives_inside_a_batch(self):
        k, m = B.batches(np.random.default_rng(5), np.full(40000, .3), 60, 10, .1)
        self.assertEqual((k.shape, m), ((40000, 6), 10))
        self.assertAlmostEqual(k.mean()/3, 1, delta=.01)
        self.assertAlmostEqual(k.var()/(2.1*(1+9*.1)), 1, delta=.02)
        self.assertAlmostEqual(np.corrcoef(k[:, 0], k[:, 1])[0, 1], 0, delta=.02)
        k, _ = B.batches(np.random.default_rng(5), np.full(40000, .3), 60, 10, 0.)
        self.assertAlmostEqual(k.var()/2.1, 1, delta=.02)

    def test_dealing_keeps_the_records(self):
        k = np.array([0, 7, 33, 60])
        g = B.deal(np.random.default_rng(2), k, 60, 10)
        np.testing.assert_array_equal(g.sum(1), k)
        self.assertEqual(g.shape, (4, 6))
        # Labels alone add no scatter: the estimate stays near zero.
        s = B.sample('broad', 111021, 0, .1, split=10)
        self.assertEqual(s[0][1].shape, (9, 6))
        np.testing.assert_array_equal(s[0][1].sum(1), B.sample('broad', 111021, 0, .1)[0][1][:, 0])

    def test_seeds_are_new(self):
        old = [(D.TUNE, 300), (D.EVAL, 2000), (D.STRESS, 1000), (D.MISFIT, 1000), (D.CLASH, 1000),
               (D.GRID, 300), (D.ZERO, 10000), (70000, 100), (90000, 10000), (110000, 8000)]
        new = [(B.EVAL, 2000), (B.CONTROL, 1000), (B.NULL, 2000)]
        blocks = sorted(old+new)
        for (a, n), (b, _) in zip(blocks, blocks[1:]):
            self.assertLessEqual(a+n, b)
        self.assertEqual((B.RUNS, B.CONTROLS, B.REPLAYS), (2000, 1000, 199))
        self.assertEqual(B.SETTING, dict(broad_half=3., pilot=90, logits=4.))


class Spread(unittest.TestCase):
    def test_recovers_the_correlation(self):
        # Large tables, unequal probabilities and unequal numbers of batches.
        rng = np.random.default_rng(6)
        p = np.linspace(.05, .95, 9)
        for rho in (0., .02, .1, .5):
            s = [(p, B.batches(rng, p, 20000, 10, rho)[0], 10), (p[::-1], B.batches(rng, p, 100000, 10, rho)[0], 10)]
            self.assertAlmostEqual(float(B.spread(s)[0]), rho, delta=.006)

    def test_by_hand(self):
        # Batches of 2 with 0, 1, 1, 2 open. Between: 2·(¼+0+0+¼) = 1 on 3. Within: 1 on 4.
        r, free = B.spread([(np.array([1.]), np.array([[0, 1, 1, 2]]), 2)])
        self.assertAlmostEqual(float(r), (4/3-1)/(4/3+1))
        self.assertAlmostEqual(float(free), 3)

    def test_repeated_identical_batches(self):
        x = np.linspace(7, 13, 9)
        k = np.repeat(np.array([0, 0, 1, 3, 5, 7, 9, 10, 10])[:, None], 6, 1)
        s = [(x, k, 10)]
        found, free = B.spread(s)
        self.assertAlmostEqual(float(found), -1/9)          # the smallest possible value
        r, _, _ = B.analyse(s, 'broad', .1, np.random.default_rng(1), ('independent', 'estimated'))
        # No extra scatter seen, so only the cutoff widens the interval. It never narrows.
        want = fit(x, k.sum(1), np.full(9, 60), fisher.ppf(.95, 1, float(free)))
        self.assertAlmostEqual(r['estimated']['low'], want['low'], places=9)
        self.assertLess(r['estimated']['low'], r['independent']['low'])
        self.assertGreater(r['estimated']['high'], r['independent']['high'])

    def test_no_repeats_is_not_estimable(self):
        for plan in B.PLANS[:2]:
            s = B.sample(plan, 111030, 0, .1)
            r, found, _ = B.analyse(s, plan, .1, np.random.default_rng(1), B.METHODS)
            self.assertIsNone(found)
            for q in ('estimated', 'replayed'):
                self.assertEqual(r[q], dict(outcome='not estimable'))
            self.assertIn('area', r['scatter'])
        with self.assertRaises(ValueError):
            B.analyse(B.sample('broad', 111030, 10, .1), 'broad', .1, None, ('scatter',))


class Edges(unittest.TestCase):
    x = np.linspace(7, 13, 9)

    def outcome(self, totals):
        k = np.array([[min(10, max(0, t-10*j)) for j in range(6)] for t in totals])
        r, _, _ = B.analyse([(self.x, k, 10)], 'broad', .1, np.random.default_rng(1), B.METHODS[:4])
        self.assertEqual(len({v['outcome'] for v in r.values()}), 1)
        return r['known']['outcome']

    def test_no_finite_estimate(self):
        self.assertEqual(self.outcome([0]*9), 'saturated')
        self.assertEqual(self.outcome([60]*9), 'saturated')
        self.assertEqual(self.outcome([0]*4+[60]*5), 'separation')
        self.assertEqual(self.outcome([0]*4+[23]+[60]*4), 'separation')
        self.assertEqual(self.outcome([30]*9), 'flat or reversed')
        self.assertEqual(self.outcome([60, 50, 40, 35, 30, 25, 20, 10, 0]), 'flat or reversed')

    def test_zero_slope(self):
        # Without tension dependence a positive area is claimed in few runs.
        cell = dict(plan='broad', size=10, rho=.1, methods=('independent', 'known', 'estimated'), how=dict(area=0.))
        rows = [B.one(cell, 112000+i) for i in range(300)]
        s = {m: B.summarize(rows, m, 0.) for m in cell['methods']}
        self.assertGreater(s['known']['failure']['count'], 100)         # half the slopes are negative
        for m in ('known', 'estimated'):
            self.assertLess(s[m]['excludes_zero']['low'], .025)
        self.assertGreater(s['independent']['excludes_zero']['count'], s['known']['excludes_zero']['count'])


class Replay(unittest.TestCase):
    def test_stack_agrees_with_single_fits(self):
        runs = [B.flat(B.sample(p, s, 10, .1)) for p in ('two-stage', 'narrow') for s in range(111040, 111070)]
        for part in (runs[:30], runs[30:]):
            x, k, n = (np.array([r[i] for r in part]) for i in range(3))
            why, a, b, loss, u, m, s = B.many(x, k, n)
            for i in range(len(part)):
                try:
                    f = fit(x[i], k[i], n[i])
                except ValueError as exc:
                    self.assertEqual(why[i], str(exc))
                    continue
                self.assertEqual(why[i], '')
                self.assertAlmostEqual(b[i]*LOGIT/s[i]/f['area'], 1, delta=1e-6)
                self.assertAlmostEqual(loss[i], f['loss'], places=7)
        self.assertGreater(sum(why != ''), 0)

    def test_pilot_placement_is_the_same_rule(self):
        x, n = D.scan(10, 4, 90)
        rng = np.random.default_rng(8)
        k = np.array([rng.binomial(10, expit((x-c)*w)) for c in np.linspace(3, 17, 40) for w in (.2, 2, 9)]
                     + [np.zeros(9), n, np.full(9, 5)])
        got = np.array(B.place(x, k, n, 4.)).T
        want = [D.place(x, q, n, 4.) for q in k]
        self.assertEqual({w[2] for w in want}, {'fit', 'separation', 'saturated', 'flat or reversed'})
        np.testing.assert_allclose(got, [w[:2] for w in want], atol=1e-6)

    def test_pilot_chooses_again(self):
        s = B.sample('two-stage', 111080, 10, .1)
        f = fit(*B.flat(s))
        seen = []
        real = B.place
        try:
            B.place = lambda *a: seen.append(real(*a)) or seen[-1]
            cut = B.replay(np.random.default_rng(1), s, f, .1, 'two-stage')
            self.assertEqual(len(seen), 1)
            self.assertGreater(np.ptp(seen[0][0]), .1)      # centres differ between repeats
            B.replay(np.random.default_rng(1), s, f, .1, 'two-stage', held=True)
            B.replay(np.random.default_rng(1), s, f, .1, 'wrong pilot')
            self.assertEqual(len(seen), 1)
        finally:
            B.place = real
        self.assertTrue(2 < cut < 12)

    def test_cutoff_is_near_the_known_one(self):
        # One long scan with many small batches: the ratio is close to chi-square.
        s = B.sample('broad', 111081, 5, 0.)
        f = fit(*B.flat(s))
        c = B.replay(np.random.default_rng(1), s, f, 0., 'broad', count=3999)
        self.assertAlmostEqual(c, CUT, delta=.35)
        # Misses go up, not away: with 6% failed repeats there is no finite cutoff.
        s = B.sample('narrow', 111042, 10, 0.)
        f = dict(area=.5, energy=5/LOGIT)
        self.assertEqual(B.replay(np.random.default_rng(1), s, f, 0., 'narrow'), np.inf)


class Decision(unittest.TestCase):
    def summary(self, hit, fail, runs=2000, why='separation'):
        good = dict(outcome='two-sided', area=8., low=7., high=9.)
        miss = dict(outcome='two-sided', area=5., low=4., high=6.)
        fits = [good]*hit+[dict(outcome=why)]*fail+[miss]*(runs-hit-fail)
        return B.summarize([dict(seed=i, fits=dict(m=q)) for i, q in enumerate(fits)], 'm')

    def test_verdicts(self):
        for hit, fail, want in ((1900, 0, 'passes'), (1875, 0, 'undercoverage'), (1925, 0, 'too conservative'),
                                (1899, 101, 'too many failures'), (1900, 100, 'passes')):
            self.assertEqual(self.summary(hit, fail)['verdict'], want, (hit, fail))
        self.assertEqual(self.summary(0, 2000, why='not estimable')['verdict'], 'not estimable')
        mixed = [dict(seed=i, fits=dict(m=dict(outcome=q))) for i, q in enumerate(['separation']*300+['not estimable']*700)]
        self.assertEqual(B.summarize(mixed, 'm')['verdict'], 'not estimable')
        self.assertEqual(self.summary(37, 0, 40)['verdict'], 'unresolved')      # 92.5% of a small sample

    def test_failures_count_as_misses_and_infinite(self):
        s = self.summary(170, 25, 200)
        self.assertEqual((s['coverage']['count'], s['coverage']['of'], s['coverage_fitted']['of']), (170, 200, 175))
        self.assertIsNone(s['width_nm2']['q90'])
        self.assertEqual((s['width_nm2']['q50'], s['too_low'], s['too_high']), (2., 5, 0))
        with self.assertRaises(RuntimeError):
            self.summary(1, 1, 3, 'crash')

    def test_archived_stress_result(self):
        # The earlier study: one batch per tension and stage, 1000 runs, seeds 30000 to 30999.
        old = json.loads((HERE/'planner/results.json').read_text())['stress']['records correlated 0.1']['designs']
        self.assertEqual({m: old[m]['coverage_all']['count'] for m in ('broad', 'two-stage')},
                         {'broad': 523, 'two-stage': 583})
        self.assertEqual(old['two-stage']['coverage_all']['of'], 1000)
        # The same counts from the seeds. The share of fitted runs has another denominator.
        new = B.archive()
        json.dumps(new)                     # goes into the saved results
        for m, hit in (('broad', 523), ('two-stage', 583)):
            self.assertEqual((new[m]['covered'], new[m]['runs'], new[m]['fitted']),
                             (hit, 1000, old[m]['coverage_fitted']['of']))

    def test_wrong_model_gets_no_recommendation(self):
        # The fitted projection is the target, not the area of the two-state generator.
        fits = [dict(outcome='two-sided', area=5.5, low=5., high=6.)]*3+[dict(outcome='separation')]
        rows = [dict(seed=i, target=t, fits=dict(m=q)) for i, (t, q) in enumerate(zip((5.2, 5.8, 7., 5.5), fits))]
        s = B.summarize(rows, 'm')
        self.assertEqual(s['verdict'], 'misspecified')
        self.assertEqual((s['coverage']['count'], s['coverage']['of']), (2, 4))
        self.assertEqual(s['coverage_two_state_area']['count'], 0)
        self.assertEqual((s['too_low'], s['too_high']), (1, 0))
        self.assertAlmostEqual(s['bias_nm2']['mean'], -.5)
        cell = dict(plan='broad', size=10, rho=.1, methods=('independent',), how=dict(kind='any'))
        self.assertLess(B.one(cell, 111090)['target'], AREA-1)

    def test_interval_of_the_width_quantile(self):
        # Order statistics 1..n: ranks from the binomial mass, summed directly.
        for n in (20, 200, 2000):
            low, high = B.span(np.arange(1., n+1))
            below = lambda j: sum(math.comb(n, i)*9**i for i in range(j+1))/10**n
            self.assertLess(below(int(low)-1), .025)
            self.assertGreaterEqual(below(int(low)), .025)
            if high is None:
                self.assertGreater(9**n/10**n, .025)
            else:
                self.assertGreaterEqual(below(int(high)-1), .975)
                self.assertLess(below(int(high)-2), .975)
        self.assertIsNone(B.span(np.r_[np.ones(85), np.full(15, np.inf)])[1])
        self.assertEqual(B.span(np.ones(2000)), [1., 1.])


class Resume(unittest.TestCase):
    def test_interrupted_cell_gives_the_same_runs(self):
        cell = dict(key='a b|10|0.1', plan='two-stage', size=10, rho=.1, first=111100,
                    methods=B.METHODS[:4], how={})
        chunk, B.CHUNK = B.CHUNK, 4
        try:
            with tempfile.TemporaryDirectory() as d:
                store = Path(d)
                whole = B.collect(cell, 10, store)
                names = sorted(q.name for q in store.iterdir())
                self.assertEqual(names, ['a-b_10_0.1_111100_111104.json', 'a-b_10_0.1_111104_111108.json',
                                         'a-b_10_0.1_111108_111110.json'])
                (store/names[1]).unlink()
                (store/names[1]).with_suffix('.part').write_text('[{"half')
                self.assertEqual(B.collect(cell, 10, store), whole)
                self.assertEqual(sorted(q.name for q in store.iterdir()), names)
                # Another seed block never reuses these files.
                other = B.collect(dict(cell, first=111200), 4, store)
                self.assertEqual(other[0]['seed'], 111200)
        finally:
            B.CHUNK = chunk
