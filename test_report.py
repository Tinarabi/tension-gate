import csv
import json
import re
import subprocess
import sys
import unittest
from pathlib import Path

HERE = Path(__file__).parent


class Report(unittest.TestCase):
    def test_numbers_follow_from_results(self):
        done = subprocess.run([sys.executable, 'report/quoted.py', '--check'], cwd=HERE, capture_output=True, text=True)
        self.assertEqual(done.returncode, 0, done.stderr)

    def test_headline_numbers(self):
        with (HERE/'dependence/decisions.csv').open() as stream:
            rows = list(csv.DictReader(stream))
        share = lambda r: 100*int(r['covered'])/int(r['runs'])
        independent_batches = [r for r in rows if r['condition'] != 'C7']
        worst = f"{min(share(r) for r in independent_batches if r['analysis'] == 'independent'):.1f}%"
        aware = [share(r) for r in independent_batches if r['analysis'] == 'replayed']
        span = f'{min(aware):.1f} to {max(aware):.1f}%'
        for name in ('README.md', 'article.md', 'report/report.md', 'report/summary.md'):
            text = (HERE/name).read_text()
            self.assertIn(worst, text, name)
            self.assertIn(span, text, name)
            self.assertIn('too wide', text, name)

    def test_links_and_figures(self):
        for path in (HERE/'README.md', HERE/'article.md', HERE/'NOTES.md', *(HERE/'report').rglob('*.md')):
            for link in re.findall(r'\]\(([^)#]+)', path.read_text()):
                if not link.startswith('http'):
                    self.assertTrue((path.parent/link).exists(), f'{path.name}: {link}')

    def test_article_figures_share_a_table(self):
        shown = ''.join((HERE/name).read_text() for name in ('article.md', 'README.md', 'report/summary.md'))
        found = list((HERE/'report/figures').glob('a[0-9]*.svg'))
        self.assertTrue(found)
        for path in found:
            number = path.stem[1:3]
            shared = [*(HERE/'report/data').glob(number+'-*.csv'), *(HERE/'report/figures').glob(number+'-*.excalidraw')]
            self.assertTrue(shared, path.name)
            self.assertIn(path.stem, shown)


if __name__ == '__main__':
    unittest.main()
