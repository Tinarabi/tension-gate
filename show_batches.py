"""Draw batches/coverage.png and build batches/index.html from the saved study."""
import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

OUT = Path('batches')
PLAN = {'broad': 'Broad', 'two-stage': 'Two-stage', 'narrow': 'Narrow'}
SIZE = {5: 'batches of 5', 10: 'batches of 10', 0: 'one batch per tension and stage'}
ANALYSIS = {'independent': 'Independent records', 'known': 'Correlation given (reference)',
            'estimated': 'Correlation estimated', 'replayed': 'Estimated, plan replayed',
            'scatter': 'Scatter about the curve', 'held': 'Replayed, second stage held'}
SHARED = 'two-state curve is right; tension is exact'
NEEDS = {
    'independent': f'every record is independent of every other; {SHARED}',
    'known': f'the true correlation is given, which no experiment has; batches are independent; {SHARED}',
    'estimated': 'you know which records share a batch; several batches per tension; batches are independent; '
                 f'one correlation at all tensions, beta-shaped fluctuation; {SHARED}',
    'scatter': f'batches are independent; all scatter about the curve comes from the batches; {SHARED}',
    'held': f'you know the batches; the second-stage tensions were fixed in advance; {SHARED}'}
NEEDS['replayed'] = NEEDS['estimated']
WORD = {'passes': 'passes', 'undercoverage': 'covers too little', 'too conservative': 'too wide',
        'too many failures': 'too many runs without an interval', 'not estimable': 'correlation not estimable',
        'unresolved': 'not decided', 'misspecified': 'wrong model, no recommendation'}


def recommendations(data):
    """Rows of the decision table: layout, correlation, analysis and the plans that pass it."""
    rows = []
    for size in (5, 10, 0):
        for rho in (0., .02, .1):
            cells = {c['plan']: c['analyses'] for c in data['main']
                     if c['batch_size'] == size and c['correlation'] == rho}
            found = []
            for m in ('independent', 'estimated', 'replayed', 'scatter'):
                plans = [p for p in PLAN if m in cells[p] and cells[p][m]['verdict'] == 'passes']
                if plans:
                    found.append((size, rho, m, plans))
            rows += found or [(size, rho, None, [])]
    return rows


def table(data):
    out = []
    for size, rho, m, plans in recommendations(data):
        head = f'<td>{SIZE[size]}</td><td>{rho:g}</td>'
        if m:
            need = NEEDS[m]+('; and the correlation really is this small' if m == 'independent' and rho else '')
            out.append(f'<tr>{head}<td>{ANALYSIS[m]}</td><td>{", ".join(PLAN[p] for p in plans)}</td>'
                       f'<td>{need}</td></tr>')
        else:
            out.append(f'<tr class="none">{head}<td colspan="3">No recommendation. No usable analysis passes.</td></tr>')
    return ''.join(out)


def controls(data):
    out = []
    for c in data['controls']:
        for m, s in c['analyses'].items():
            out.append(f'<tr><td>{c["condition"]}</td><td>{PLAN.get(c["plan"], c["plan"])}</td><td>{c["correlation"]:g}</td>'
                       f'<td>{ANALYSIS[m]}</td><td>{s["coverage"]["count"]}/{s["runs"]}</td><td>{s["failure"]["count"]}</td>'
                       f'<td>{WORD[s["verdict"]]}</td></tr>')
    return ''.join(out)


def page(data, examples, out=OUT):
    keep = ('runs', 'failure', 'coverage', 'width_nm2', 'bias_nm2', 'verdict', 'reasons')
    cells = {f"{c['plan']}|{c['batch_size']}|{c['correlation']:g}":
             dict(analyses={m: {q: s[q] for q in keep} for m, s in c['analyses'].items()},
                  found=c['found_correlation']) for c in data['main']}
    runs = {f'{p}|{s}|{float(r):g}': v for (p, s, r), v in ((k.split('|'), v) for k, v in examples.items())}
    small = dict(area_nm2=data['area_nm2'], cells=cells, runs=runs, names=ANALYSIS, needs=NEEDS, word=WORD)
    text = Path('batches.in').read_text(encoding='utf8')
    for mark, value in (('/*DATA*/null', json.dumps(small, separators=(',', ':'), allow_nan=False)),
                        ('<!--DECISIONS-->', table(data)), ('<!--CONTROLS-->', controls(data))):
        if text.count(mark) != 1:
            raise ValueError(f'template needs one {mark}')
        text = text.replace(mark, value)
    out.mkdir(exist_ok=True)
    (out/'index.html').write_text(text, encoding='utf8')


def figure(data, out=OUT):
    plt.rcParams.update({'font.size': 12, 'svg.hashsalt': 'x'})
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.6))
    fig.subplots_adjust(left=.065, right=.98, bottom=.13, top=.8, wspace=.24)
    look = {(c['plan'], c['correlation']): c['analyses'] for c in data['main'] if c['batch_size'] == 10}
    lines = [(m, p, col, dash, mark) for m, col in (('independent', '#b13d0b'), ('replayed', '#12685f'))
             for p, dash, mark in (('broad', '--', 's'), ('two-stage', '-', 'o'))]
    for m, p, col, dash, mark in lines:
        s = [look[p, r][m] for r in (0., .02, .1)]
        y = [100*q['coverage']['share'] for q in s]
        err = [[y[i]-100*q['coverage']['low'] for i, q in enumerate(s)],
               [100*q['coverage']['high']-y[i] for i, q in enumerate(s)]]
        label = f"{PLAN[p]}, {'independent-record' if m == 'independent' else 'batch-aware (replayed)'}"
        axes[0].errorbar(range(3), y, err, color=col, ls=dash, marker=mark, lw=1.8, ms=5, capsize=2, label=label)
        axes[1].plot(range(3), [q['width_nm2']['q90'] for q in s], color=col, ls=dash, marker=mark, lw=1.8, ms=5)
    axes[0].axhline(95, color='#56626f', lw=1, ls=':')
    axes[0].set_title('Runs whose 95% interval holds the true area (%)', loc='left', fontsize=12)
    axes[1].set_title('Width reached by 9 in 10 runs (nm²)', loc='left', fontsize=12)
    axes[1].set_ylim(0, 7)
    for a in axes:
        a.set_xticks(range(3), ['0', '0.02', '0.1'])
        a.set_xlabel('Correlation within a batch of 10 records')
        a.spines[['top', 'right']].set_visible(False)
        a.grid(axis='y', color='#e3e7eb', lw=.8)
    fig.legend(*axes[0].get_legend_handles_labels(), loc='upper center', ncol=2, frameon=False, fontsize=10.5)
    fig.savefig(out/'coverage.png', dpi=140, metadata={'Software': None})
    plt.close(fig)


if __name__ == '__main__':
    data = json.loads((OUT/'results.json').read_text())
    figure(data)
    page(data, json.loads((OUT/'examples.json').read_text()))
