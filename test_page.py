"""Check the saved batch results, the quoted numbers and the batch page."""
import csv
import gzip
import hashlib
import json
import re
import tempfile
import unittest
from collections import defaultdict
from pathlib import Path
import numpy as np
from scipy.stats import binomtest
import batches as B
import show_batches as S

HERE = Path(__file__).parent
DATA = json.loads((HERE/'batches/results.json').read_text())
EXAMPLES = json.loads((HERE/'batches/examples.json').read_text())
PAGE = (HERE/'batches/index.html').read_text(encoding='utf8')
README = (HERE/'README.md').read_text(encoding='utf8')
METHODS = (HERE/'methods.md').read_text(encoding='utf8')
AREA = 2*1.380649e-23*300/1e-21


def recount():
    """Runs, covered, failed and the 90% width of every analysis, from the saved runs alone."""
    out = defaultdict(lambda: dict(runs=0, covered=0, failed=0, zero=0, width=[]))
    with gzip.open(HERE/'batches/runs.csv.gz', 'rt') as stream:
        for r in csv.DictReader(stream):
            # "true area" of a control is in its name; a wrong model has a target per run.
            true = {'zero area': 0., 'half the area': AREA/2, 'twice the area': 2*AREA}.get(r['condition'], AREA)
            true = float(r['target_nm2']) if r['target_nm2'] else true
            for m in B.COLUMNS:
                if not r[m+'_outcome']:
                    continue
                c = out[r['condition'], r['plan'], int(r['batch_size']), float(r['correlation']), m]
                c['runs'] += 1
                if r[m+'_area_nm2']:
                    low, high = float(r[m+'_low_nm2']), float(r[m+'_high_nm2'])
                    c['covered'] += low <= true <= high
                    c['zero'] += low > 0
                    c['width'].append(high-low)
                else:
                    c['failed'] += 1
                    c['width'].append(np.inf)
    return out


COUNT = recount()


def pct(*key):
    c = COUNT[key]
    # Halves round up, as on the page.
    return f"{(2000*c['covered']+c['runs'])//(2*c['runs'])/10:.1f}"


def q90(*key):
    w = np.sort(COUNT[key]['width'])
    return w[int(np.ceil(.9*len(w)))-1]


def both(f, rho, m):
    return tuple(f('main', p, 10, rho, m) for p in ('broad', 'two-stage'))


class Saved(unittest.TestCase):
    def test_summaries_are_the_saved_runs(self):
        seen = 0
        for part in DATA['main']+DATA['controls']:
            for m, s in part['analyses'].items():
                c = COUNT[part['condition'], part['plan'], part['batch_size'], part['correlation'], m]
                key = (part['condition'], part['plan'], part['batch_size'], part['correlation'], m)
                self.assertEqual((c['runs'], c['covered'], c['failed'], c['zero']),
                                 (s['runs'], s['coverage']['count'], s['failure']['count'],
                                  s['excludes_zero']['count']), key)
                exact = binomtest(c['covered'], c['runs']).proportion_ci(method='exact')
                self.assertAlmostEqual(s['coverage']['low'], exact.low, places=9)
                self.assertAlmostEqual(s['coverage']['high'], exact.high, places=9)
                w = q90(*key)
                if np.isfinite(w):
                    self.assertAlmostEqual(s['width_nm2']['q90'], w, delta=1e-3)
                else:
                    self.assertIsNone(s['width_nm2']['q90'])
                seen += 1
        self.assertEqual(seen, len(COUNT))
        self.assertEqual((len(DATA['main']), len(DATA['controls'])), (27, 24))
        self.assertEqual({c['runs'] for k, c in COUNT.items() if k[0] == 'main'}, {2000})

    def test_verdicts_follow_the_rule(self):
        for part in DATA['main']+DATA['controls']:
            for s in part['analyses'].values():
                low, high, share = (s['coverage'][q] for q in ('low', 'high', 'share'))
                if part['condition'] in ('any current counts as open', 'only full current counts'):
                    want = 'misspecified'
                elif s['reasons'].get('not estimable') and s['failure']['count'] == s['runs']:
                    want = 'not estimable'
                elif s['failure']['count']*20 > s['runs']:
                    want = 'too many failures'
                elif high < .95:
                    want = 'undercoverage'
                elif low > .95:
                    want = 'too conservative'
                else:
                    want = 'passes' if share >= .93 else 'unresolved'
                self.assertEqual(s['verdict'], want)

    def test_saved_examples_come_from_their_seeds(self):
        for key in ('two-stage|10|0.1', 'broad|0|0.02', 'narrow|5|0.1'):
            plan, size, rho = key.split('|')
            for kind, run in EXAMPLES[key].items():
                if not run:
                    continue
                stages = B.sample(plan, run['seed'], int(size), float(rho))
                self.assertEqual([s['open'] for s in run['stages']], [k.tolist() for _, k, _ in stages], (key, kind))
                cell = dict(plan=plan, size=int(size), rho=float(rho), how={},
                            methods=B.METHODS[:4] if int(size) else B.METHODS)
                fits = B.one(cell, run['seed'])['fits']
                for m, f in run['fits'].items():
                    self.assertEqual(f['outcome'], fits[m]['outcome'])
                    for q in ('area', 'low', 'high'):
                        if q in f:
                            self.assertAlmostEqual(f[q], fits[m][q], delta=1e-5)


class Quoted(unittest.TestCase):
    def test_readme_answer_and_table(self):
        a, b = both(pct, .1, 'independent')
        self.assertIn(f'contains the true area in {a}% of runs (broad scan) and {b}%', README)
        a, b = both(pct, .1, 'replayed')
        self.assertIn(f'contains it in {a}% and {b}%', README)
        w = [f'{v:.2f}' for m in ('replayed', 'independent') for v in both(q90, .1, m)]
        self.assertIn(f'reach {w[0]} and {w[1]} nm², not {w[2]} and {w[3]}', README)
        for name, m in (('Independent records', 'independent'), ('Batch-aware, replayed', 'replayed')):
            cover = ' | '.join('{} / {}%'.format(*both(pct, r, m)) for r in (0., .02, .1))
            self.assertIn(f'| {name}: contains true area | {cover} |', README)
            wide = ' | '.join('{:.2f} / {:.2f} nm²'.format(*both(q90, r, m)) for r in (0., .02, .1))
            self.assertIn(f'| {name}: width reached by 9 in 10 | {wide} |', README)

    def test_readme_limits(self):
        one = [pct('main', p, 0, .1, 'independent') for p in ('broad', 'two-stage')]
        self.assertIn(f'only {one[0]}% (broad) and {one[1]}% (two-stage)', README)
        false = [pct('one batch labelled as several', p, 0, .1, 'replayed') for p in ('broad', 'two-stage')]
        self.assertIn(f'in {false[0]}% and {false[1]}% of runs', README)
        passed = [s['analyses'] for s in DATA['main'] if s['batch_size'] == 10 and s['plan'] != 'narrow']
        self.assertEqual(sum(a['estimated']['verdict'] == 'passes' for a in passed), 3)
        self.assertEqual(sum(a['estimated']['verdict'] == 'too conservative' for a in passed), 3)
        self.assertEqual(sum(a['replayed']['verdict'] == 'passes' for a in passed), 6)
        self.assertIn('passed three of the six settings', README)
        self.assertFalse(any(s['analyses']['scatter']['verdict'] == 'passes' for s in DATA['main'] if not s['batch_size']))
        self.assertTrue(all(a['verdict'] in ('too many failures', 'not estimable')
                            for s in DATA['main'] if s['plan'] == 'narrow' for a in s['analyses'].values()))

    def test_another_area_is_a_limit(self):
        runs = {p['plan']: p['analyses']['replayed'] for p in json.loads((HERE/'batches/results.json').read_text())['controls']
                if p['condition'] == 'twice the area' and p['correlation'] == .1}
        broad, two = runs['broad'], runs['two-stage']
        self.assertIn(f"gave no interval in {100*broad['failure']['share']:.1f}% of {broad['runs']} runs and contained the true area in "
                      f"{100*broad['coverage']['share']:.1f}%. The two-stage plan contained it in {100*two['coverage']['share']:.1f}%", README)
        self.assertIn(f"no interval in {broad['failure']['count']} of 1000 broad runs and covered {broad['coverage']['count']}. "
                      f"It covered {two['coverage']['count']} of 1000", (HERE/'methods.md').read_text(encoding='utf8'))

    def test_methods_numbers(self):
        c = lambda rho, m: COUNT['second stage held in the replay', 'two-stage', 10, rho, m]['covered']
        self.assertIn(f"{c(0., 'held')} against {c(0., 'replayed')} at correlation 0 and "
                      f"{c(.1, 'held')} against {c(.1, 'replayed')} at 0.1", METHODS)
        z = lambda m: 100*COUNT['zero area', 'two-stage', 10, .1, m]['zero']/2000
        self.assertIn(f"in {z('independent'):.2f}% of runs at correlation 0.1", METHODS)
        self.assertIn(f"does so in {z('estimated'):.2f}%", METHODS)
        row = next(r for r in DATA['width'] if (r['batch_size'], r['correlation'], r['analysis']) == (10, .1, 'replayed'))
        d = row['two_stage_minus_broad']
        text = '{:.2f} nm² (95% bootstrap interval {:.2f} to {:.2f})'.format(d['difference_nm2'], d['low'], d['high'])
        self.assertIn(text.replace('-', '−'), METHODS)

    def test_width_only_where_both_pass(self):
        verdict = {(s['plan'], s['batch_size'], s['correlation']): s['analyses'] for s in DATA['main']}
        for row in DATA['width']:
            passed = all(verdict[p, row['batch_size'], row['correlation']][row['analysis']]['verdict'] == 'passes'
                         for p in ('broad', 'two-stage'))
            self.assertEqual((row['compared'], 'two_stage_minus_broad' in row), (passed, passed))


class Page(unittest.TestCase):
    def test_page_is_built_from_the_saved_results(self):
        with tempfile.TemporaryDirectory() as d:
            S.page(DATA, EXAMPLES, Path(d))
            self.assertEqual((Path(d)/'index.html').read_text(encoding='utf8'), PAGE)

    def test_numbers_inside_the_page(self):
        small = json.loads(re.search(r'const D=(\{.*?\}),\$=i=>', PAGE).group(1))
        self.assertEqual(len(small['cells']), 27)
        for key, cell in small['cells'].items():
            plan, size, rho = key.split('|')
            for m, s in cell['analyses'].items():
                c = COUNT['main', plan, int(size), float(rho), m]
                self.assertEqual((s['coverage']['count'], s['failure']['count'], s['runs']),
                                 (c['covered'], c['failed'], c['runs']))
        self.assertEqual(len(small['runs']), 27)
        self.assertIsNone(small['runs']['narrow|10|0.1']['failed']['fits']['independent'].get('area'))

    def test_each_recommendation_states_its_assumptions(self):
        body = PAGE.split('<tbody><!--')[0].split('id="decisions"')[1].split('</table>')[0]
        rows = re.findall(r'<tr[^>]*><td>(.*?)</tr>', body)
        cells = defaultdict(dict)
        for s in DATA['main']:
            for m, a in s['analyses'].items():
                if a['verdict'] == 'passes' and m != 'known':
                    cells[s['batch_size'], s['correlation'], m][s['plan']] = True
        found = [r for r in rows if 'No recommendation' not in r]
        self.assertEqual(len(found), len(cells))
        for (size, rho, m), plans in cells.items():
            head = f'{S.SIZE[size]}</td><td>{rho:g}</td><td>{S.ANALYSIS[m]}</td><td>' + ', '.join(
                S.PLAN[p] for p in S.PLAN if p in plans) + '</td><td>'
            row = next(r for r in found if r.startswith(head))
            self.assertIn('two-state curve is right; tension is exact', row)
            self.assertIn('independent' if m == 'independent' else 'you know which records share a batch', row)
            self.assertEqual('the correlation really is this small' in row, m == 'independent' and rho > 0)
        self.assertNotIn(S.ANALYSIS['known'], body)

    def test_warnings(self):
        self.assertIn('do not treat any interval here as safe', PAGE)
        self.assertIn('Invalid inference: correlated records are counted as independent.', PAGE)
        self.assertIn('Correlation in time within a channel was not simulated.', PAGE)
        for name in ('planner.in', 'planner/index.html'):
            text = (HERE/name).read_text(encoding='utf8')
            self.assertIn('Every interval on this page assumes that all 540 records are independent.', text)
            self.assertIn('href="../batches/index.html"', text)
        self.assertIn('should be treated as safe', README)
        self.assertIn('(batches/index.html)', README)

    def test_links_and_no_network(self):
        for h in re.findall(r'href="([^"#]+)"', PAGE):
            if not h.startswith(('data:', 'blob:')):
                self.assertTrue((HERE/'batches'/h).resolve().exists(), h)
        for h in re.findall(r'\]\(([^)]+)\)', README):
            if not h.startswith('http'):
                self.assertTrue((HERE/h).exists(), h)
        self.assertNotRegex(PAGE, r'(src=|fetch\(|https?://(?!www\.w3))')


if __name__ == '__main__':
    unittest.main()
