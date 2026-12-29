"""Check the test of the accepted interval: saved runs, quoted numbers, page."""
import csv
import gzip
import hashlib
import json
import re
import tempfile
import unittest
from collections import defaultdict
from math import asin, pi
from pathlib import Path
import numpy as np
from scipy.stats import binomtest
import attenuation
import batches as B
import designs as D
import formulas
import phase4 as P
import show_phase4 as S

HERE = Path(__file__).parent
OUT = HERE/'dependence'
DATA = json.loads((OUT/'results.json').read_text())
SETTINGS = json.loads((OUT/'settings.json').read_text())
CONDS = {c['id']: c for c in DATA['conditions']}
ARTICLE, README, PAGE = ((HERE/q).read_text(encoding='utf8') for q in ('article.md', 'README.md', 'dependence/index.html'))
AREA = SETTINGS['area_nm2']
CELLS = [(c, p, m) for c in CONDS for p in ('broad', 'two-stage') for m in ('independent', 'replayed')]


def saved():
    with gzip.open(OUT/'runs.csv.gz', 'rt') as stream:
        return list(csv.DictReader(stream))


RUNS = saved()


def count(cond, plan, m):
    rows = [r for r in RUNS if (r['condition'], r['plan']) == (cond, plan)]
    fitted = [r for r in rows if r[m+'_area_nm2']]
    low, high = (np.array([float(r[f'{m}_{q}_nm2']) for r in fitted]) for q in ('low', 'high'))
    width = np.sort(np.r_[high-low, np.full(len(rows)-len(fitted), np.inf)])
    return dict(runs=len(rows), covered=int(((low <= AREA) & (AREA <= high)).sum()), failed=len(rows)-len(fitted),
                q90=width[int(np.ceil(.9*len(width)))-1],
                bias=float(np.mean([float(r[m+'_area_nm2']) for r in fitted])-AREA))


COUNT = {k: count(*k) for k in CELLS}


def pct(*key):
    c = COUNT[key]
    return f"{100*c['covered']/c['runs']:.1f}"


class Saved(unittest.TestCase):
    def test_summaries_are_the_saved_runs(self):
        for (c, p, m), own in COUNT.items():
            s = CONDS[c]['plans'][p]['analyses'][m]
            self.assertEqual((own['runs'], own['covered'], own['failed']),
                             (s['runs'], s['coverage']['count'], s['failure']['count']))
            self.assertAlmostEqual(own['q90'], s['width_nm2']['q90'], delta=1e-4)
            exact = binomtest(own['covered'], own['runs']).proportion_ci(method='exact')
            self.assertAlmostEqual(s['coverage']['low'], exact.low, places=9)
            self.assertAlmostEqual(s['coverage']['high'], exact.high, places=9)
        self.assertEqual({c['runs'] for c in COUNT.values()}, {2048})
        self.assertEqual(sum(c['failed'] for c in COUNT.values()), 0)

    def test_runs_come_from_the_supplied_seeds(self):
        spawned = P.spawn(SETTINGS['seeds'])
        self.assertEqual((len(SETTINGS['seeds']), len(spawned)), (64, 2048))
        for r in RUNS[::97]:
            self.assertEqual(spawned[int(r['run_seed'])], (int(r['supplied_seed']), int(r['k'])))

    def test_saved_rows_can_be_made_again(self):
        ids = [c['id'] for c in SETTINGS['conditions']]
        for r in RUNS[5::1900]:
            ci = ids.index(r['condition'])
            made = P.one(formulas, SETTINGS['conditions'][ci], ci, r['plan'], int(r['run_seed']), AREA,
                         ('independent', 'replayed'), 0)
            for m in ('independent', 'replayed'):
                for q in ('area', 'low', 'high'):
                    self.assertAlmostEqual(made['fits'][m][q], float(r[f'{m}_{q}_nm2']), delta=1e-4)         # saved with six digits

    def test_frozen_parts_are_unchanged(self):
        want = dict(gate='aa6c5d192f4b6422f959cc0902b009805444ffb265117e16e49094638f8f4791',
                    designs='5716fe11eaa37b6eac02ab7780e7235e7301f57f9e048eb723410e3149f07e28',
                    batches='975007379cdfd9b12c338be1c67a1b1bd2c3b74f21464b99018d3211229ae80d')
        for name, digest in want.items():
            self.assertEqual(hashlib.sha256((HERE/f'{name}.py').read_bytes()).hexdigest(), digest)
        self.assertEqual(hashlib.sha256((OUT/'settings.json').read_bytes()).hexdigest(),
                         '9d0b4603b7ef71b7b0dd04af782d30888723548677e3e143de4eccc6d23a7534')


class Generators(unittest.TestCase):
    """The measured correlation in a batch against the value from the formula, at p = 1/2."""
    def test_correlations(self):
        def mean(m, at):
            return 2*sum((m-k)*at(k) for k in range(1, m))/(m*(m-1))
        latent = lambda r: 2/pi*asin(r)
        want = dict(C1=0., C2=mean(10, lambda k: .073**k), C3=mean(10, lambda k: .43**k),
                    C4=mean(5, lambda k: latent(.62**k)), C5=mean(10, lambda k: (-.23)**k),
                    C6=mean(10, lambda k: latent(.37*.96**k+.63*.31**k)))
        for c, value in want.items():
            self.assertAlmostEqual(CONDS[c]['correlation']['within'], value, delta=.004, msg=c)
            self.assertAlmostEqual(CONDS[c]['correlation']['between'], 0, delta=.002, msg=c)
        self.assertGreater(CONDS['C7']['correlation']['between'], .02)

    def test_a_flat_probability_hides_the_wander(self):
        """The measurement as frozen, one half at every tension, sees nothing in C7."""
        rng = np.random.default_rng(1)
        half = lambda t: np.full(np.shape(t), .5)
        z = np.concatenate([formulas.sample(SETTINGS['conditions'][6], rng, half, np.full(9, 10.), 60, 10, 0, {})-5
                            for _ in range(2000)])
        self.assertAlmostEqual(((z**2).mean()/2.5-1)/9, 0, delta=.005)

    def test_wander_order_and_carry_over(self):
        cond = dict(SETTINGS['conditions'][6], parameters=dict(s=1., psi=1.))
        memory, x = {}, np.linspace(9, 11, 9)
        seen = []
        curve = lambda t: seen.append(t) or np.full(t.shape, .5)
        for stage in (0, 1):
            formulas.sample(cond, np.random.default_rng(stage), curve, x, 50, 10, stage, memory)
        shift = [x[:, None]-t for t in seen if t.ndim == 2]
        self.assertEqual(len(shift), 2)
        np.testing.assert_allclose(shift[0], shift[0][0, 0])
        np.testing.assert_allclose(shift[1], shift[0][0, 0])


class Claims(unittest.TestCase):
    def test_predictions(self):
        verdict = lambda c, p, m: CONDS[c]['plans'][p]['analyses'][m]['verdict']
        big = [c for c in CONDS if (CONDS[c]['records_per_batch']-1)*CONDS[c]['correlation']['within'] >= .15]
        self.assertEqual(big, ['C3', 'C4', 'C6', 'C7'])
        linked = [c for c in CONDS if abs(CONDS[c]['correlation']['between']) >= .01]
        self.assertEqual(linked, ['C7'])
        for p in ('broad', 'two-stage'):
            for c in big:
                self.assertEqual(verdict(c, p, 'independent'), 'undercoverage')
            for c in ('C1', 'C2', 'C3', 'C4', 'C5'):
                s = CONDS[c]['plans'][p]['analyses']['replayed']['coverage']
                self.assertTrue(s['share'] >= .93 and s['high'] >= .95)
            self.assertEqual(verdict('C7', p, 'replayed'), 'undercoverage')
        both = [c for c in CONDS if CONDS[c]['width']['replayed']['compared']]
        self.assertEqual(both, ['C2', 'C3'])
        for c in both:
            d = CONDS[c]['width']['replayed']['two_stage_minus_broad']
            self.assertLess(d['high'], 0)
            self.assertIn(f"{-d['difference_nm2']:.2f} nm²", ARTICLE)
            self.assertIn(f"{-d['high']:.2f} to {-d['low']:.2f}" if c == 'C2' else
                          f"({-d['high']:.2f} to {-d['low']:.2f})", ARTICLE)
        wide = [(c, p) for c, p, m in CELLS if m == 'replayed' and verdict(c, p, m) == 'too conservative']
        self.assertEqual(wide, [('C1', 'two-stage'), ('C4', 'broad'), ('C5', 'two-stage'), ('C6', 'broad')])

    def test_article_table_and_ranges(self):
        names = dict(C1='C1 No memory', C2='C2 Weak Markov memory', C3='C3 Strong Markov memory',
                     C4='C4 Latent autoregression', C5='C5 Alternating records', C6='C6 Fast and slow memory',
                     C7='C7 Midpoint wanders between batches')
        for c, name in names.items():
            w = f"{CONDS[c]['correlation']['within']:.3f}".replace('-', '−')
            cells = ' | '.join('{} / {}%'.format(pct(c, 'broad', m), pct(c, 'two-stage', m))
                               for m in ('independent', 'replayed'))
            self.assertIn(f'| {name} | {w} | {cells} |', ARTICLE)
        good = [float(pct(c, p, m)) for c, p, m in CELLS if m == 'replayed' and c != 'C7']
        self.assertIn(f'contains it there in {min(good):.1f} to {max(good):.1f}% of runs', README)
        self.assertIn(f'held the true area in {min(good):.1f} to {max(good):.1f}% of runs', ARTICLE)
        self.assertIn(f"only {pct('C7', 'broad', 'replayed')}% (broad) and {pct('C7', 'two-stage', 'replayed')}%", README)
        apart = min(float(pct(c, p, m)) for c, p, m in CELLS if m == 'independent' and c != 'C7')
        self.assertIn(f'as few as {apart:.1f}% of runs when batches are independent', README)
        self.assertIn(f'down to {apart:.1f}% at worst', ARTICLE)
        self.assertIn(f"in {pct('C7', 'broad', 'independent')}% of runs (broad scan)", README)
        for text in (README, ARTICLE):
            self.assertIn('eight of', text.lower())
            self.assertIn('four are too wide', text)
        verdicts = [CONDS[c]['plans'][p]['analyses'][m]['verdict'] for c, p, m in CELLS if m == 'replayed' and c != 'C7']
        self.assertEqual((verdicts.count('passes'), verdicts.count('too conservative')), (8, 4))
        self.assertEqual(min(COUNT, key=lambda k: COUNT[k]['q90']), ('C7', 'two-stage', 'independent'))
        self.assertIn(f"correlation {CONDS['C7']['correlation']['between']:.3f} between batches", ARTICLE)
        self.assertEqual(round(float(pct('C7', 'two-stage', 'independent'))), 34)

    def test_where_the_batch_aware_interval_is_wider(self):
        width = lambda c, p, m, q: CONDS[c]['plans'][p]['analyses'][m]['width_nm2'][q]
        for p in ('broad', 'two-stage'):
            for c in ('C2', 'C3', 'C4', 'C6', 'C7'):
                for q in ('q50', 'q90'):
                    self.assertGreater(width(c, p, 'replayed', q), width(c, p, 'independent', q))
            self.assertLess(width('C5', p, 'replayed', 'q50'), width('C5', p, 'independent', 'q50'))
        a, b = ('{:.2f} against {:.2f} nm²'.format(width('C5', p, 'replayed', 'q50'), width('C5', p, 'independent', 'q50'))
                for p in ('broad', 'two-stage'))
        self.assertIn(f"{a.replace(' nm²', ' nm² (broad)')} and {b} (two-stage)", ARTICLE)

    def test_article_widths_and_bias(self):
        q = lambda *k: f"{COUNT[k]['q90']:.2f}"
        self.assertIn(f"{q('C1', 'broad', 'replayed')} against {q('C1', 'broad', 'independent')} nm² for the broad scan and "
                      f"{q('C1', 'two-stage', 'replayed')} against {q('C1', 'two-stage', 'independent')} nm²", ARTICLE)
        self.assertIn(f"needs {q('C3', 'broad', 'replayed')} nm² where the independent analysis claimed "
                      f"{q('C3', 'broad', 'independent')}", ARTICLE)
        low = [-COUNT['C7', p, 'independent']['bias'] for p in ('broad', 'two-stage')]
        self.assertIn(f'by {low[0]:.1f} nm² (broad) and {low[1]:.1f} nm² (two-stage)', ARTICLE)
        self.assertIn(f'area of about {attenuation.projected():.1f} nm², not 8.28', ARTICLE)

    def test_article_inflation_earlier_results_and_recalculation(self):
        rho = CONDS['C3']['correlation']['within']
        self.assertIn(f'ρ = {rho:.3f} the factor is {1+9*rho:.2f}', ARTICLE)
        self.assertIn(f'as {10/(1+9*rho):.1f} independent records', ARTICLE)
        old = {(c['plan'], c['batch_size'], c['correlation']): c['analyses']
               for c in json.loads((HERE/'batches/results.json').read_text())['main']}
        a, b, c, d = (100*old[p, 10, .1][m]['coverage']['share'] for m in ('replayed', 'independent')
                      for p in ('broad', 'two-stage'))
        self.assertIn(f'covered {a:.1f}% (broad) and {b:.1f}% (two-stage) where the independent-record interval '
                      f'covered {c:.1f}% and {d:.1f}%', ARTICLE)
        archive = B.archive()
        self.assertIn(f"{archive['broad']['covered']} and {archive['two-stage']['covered']} of 1000", ARTICLE)
        check = json.loads((OUT/'independent.json').read_text())
        self.assertEqual(len(check), 8)
        for r in check:
            self.assertAlmostEqual(r['study_share'], COUNT[r['condition'], r['plan'], r['analysis']]['covered']/2048)
        far = [r for r in check if abs(r['difference_in_se']) > 1.2]
        self.assertEqual([(r['condition'], r['plan'], r['analysis']) for r in far], [('C3', 'two-stage', 'independent')])
        again = json.loads((OUT/'recheck.json').read_text())
        self.assertIn(f"{100*far[0]['covered']/far[0]['runs']:.1f}% against {100*far[0]['study_share']:.1f}%", ARTICLE)
        self.assertIn(f"{again['runs']} runs of the study's own code gave {100*again['covered']/again['runs']:.1f}%", ARTICLE)


class Page(unittest.TestCase):
    def test_page_and_table_are_built_from_the_saved_results(self):
        with tempfile.TemporaryDirectory() as d:
            S.page(DATA, RUNS, Path(d))
            S.write_decisions(DATA, Path(d))
            self.assertEqual((Path(d)/'index.html').read_text(encoding='utf8'), PAGE)
            self.assertEqual((Path(d)/'decisions.csv').read_text(encoding='utf8'),
                             (OUT/'decisions.csv').read_text(encoding='utf8'))

    def test_decisions_mean_what_they_say(self):
        with open(OUT/'decisions.csv', encoding='utf8') as stream:
            rows = list(csv.DictReader(stream))
        self.assertEqual(len(rows), 28)
        for r in rows:
            s = CONDS[r['condition']]['plans'][r['plan']]['analyses'][r['analysis']]
            self.assertEqual(r['recommended'], 'yes' if s['verdict'] == 'passes' else 'no')
            self.assertEqual(r['verdict'], s['verdict'])
            if r['condition'] == 'C7':
                self.assertEqual(r['dependence_assumption_met'], 'no: batches depend on each other')
        self.assertEqual((S.WORD['passes'], S.WORD['too conservative'], S.WORD['undercoverage']),
                         ('passes', 'too wide', 'covers too little'))

    def test_numbers_inside_the_page(self):
        small = json.loads(re.search(r'const D=(\{.*?\}),\$=i=>', PAGE).group(1))
        for cell in small['cells']:
            for p in ('broad', 'two-stage'):
                for m in ('independent', 'replayed'):
                    own = COUNT[cell['id'], p, m]
                    s = cell['plans'][p][m]
                    self.assertEqual((s['coverage']['count'], s['runs']), (own['covered'], own['runs']))
                    rows = [r for r in RUNS if (r['condition'], r['plan']) == (cell['id'], p)][:100]
                    self.assertEqual(cell['shown'][p][m],
                                     [[float(r[m+'_low_nm2']), float(r[m+'_high_nm2'])] for r in rows])

    def test_only_local_links(self):
        for link in re.findall(r'href="([^"]*)"', PAGE):
            if link != 'data:,':
                self.assertTrue((OUT/link).exists(), link)
        self.assertNotRegex(PAGE, r'https?://|fetch\(|XMLHttpRequest')


if __name__ == '__main__':
    unittest.main()
