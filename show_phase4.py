"""Draw the figures, the decision table and the offline page from the saved test runs."""
import csv
import gzip
import io
import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = Path(__file__).parent
NAMES = dict(C1='No memory', C2='Weak Markov memory', C3='Strong Markov memory',
             C4='Latent autoregression, batches of 5', C5='Alternating records',
             C6='Fast and slow memory', C7='Midpoint wanders between batches')
PLAN = {'broad': 'Broad scan', 'two-stage': 'Two-stage'}
ANALYSIS = {'independent': 'Records counted as independent', 'replayed': 'Batch-aware, plan replayed'}
WORD = {'passes': 'passes', 'undercoverage': 'covers too little', 'too conservative': 'too wide',
        'too many failures': 'too many runs without an interval', 'unresolved': 'not decided',
        'not estimable': 'correlation not estimable', 'misspecified': 'wrong model'}
NEEDS = {'independent': 'no record depends on another; two-state curve with a fixed midpoint; exact tension',
         'replayed': 'you know which records share a batch; batches are independent of each other; several batches '
                     'per tension in at least one stage (with batches of 10 the pilot does not inform the correlation); one correlation at all tensions; two-state curve with a fixed midpoint; exact tension'}
INDEPENDENT = .002          # a measured correlation below this is taken as none
SHOWN = 100                 # intervals per panel on the page
COLOR = {'independent': '#a63c0e', 'replayed': '#12685f'}


def load(out=HERE/'dependence'):
    data = json.loads((out/'results.json').read_text(encoding='utf8'))
    with gzip.open(out/'runs.csv.gz', 'rt') as stream:
        return data, list(csv.DictReader(stream))


def met(condition, analysis):
    """Does the condition satisfy the dependence assumption of the analysis?

    The measured correlations decide. They say nothing about the other assumptions.
    """
    within, between = (condition['correlation'][q] for q in ('within', 'between'))
    if abs(between) >= INDEPENDENT:
        return 'no: batches depend on each other'
    if analysis == 'independent' and abs(within) >= INDEPENDENT:
        return 'no: records in a batch depend on each other'
    return 'yes'


def decisions(data):
    """One row per condition, plan and analysis, whether or not it passes."""
    out = []
    for c in data['conditions']:
        for plan, p in c['plans'].items():
            for m, s in p['analyses'].items():
                out.append(dict(condition=c['id'], name=NAMES[c['id']], records_per_batch=c['records_per_batch'],
                                within=round(c['correlation']['within'], 4), between=round(c['correlation']['between'], 4),
                                plan=plan, analysis=m, runs=s['runs'], covered=s['coverage']['count'],
                                no_interval=s['failure']['count'], verdict=s['verdict'],
                                recommended='yes' if s['verdict'] == 'passes' else 'no',
                                dependence_assumption_met=met(c, m), needs=NEEDS[m]))
    return out


def write_decisions(data, out):
    rows = decisions(data)
    text = io.StringIO()
    w = csv.DictWriter(text, rows[0], lineterminator='\n')
    w.writeheader()
    w.writerows(rows)
    (out/'decisions.csv').write_text(text.getvalue(), encoding='utf8')


def interval(row, m):
    if not row[m+'_area_nm2']:
        return None
    return [float(row[m+'_low_nm2']), float(row[m+'_high_nm2'])]


def page(data, runs, out):
    again = json.loads((HERE/'dependence/recheck.json').read_text())
    cells = []
    for c in data['conditions']:
        shown = {p: {m: [interval(r, m) for r in [r for r in runs if (r['condition'], r['plan']) == (c['id'], p)][:SHOWN]]
                     for m in ANALYSIS} for p in PLAN}
        plans = {p: {m: {q: s[q] for q in ('runs', 'coverage', 'failure', 'width_nm2', 'verdict')} | dict(met=met(c, m))
                     for m, s in c['plans'][p]['analyses'].items()} for p in PLAN}
        cells.append(dict(id=c['id'], name=NAMES[c['id']], m=c['records_per_batch'], formula=c['model_formula'],
                          parameters=c['parameters'], correlation=c['correlation'], plans=plans, shown=shown,
                          width=c['width']))
    small = dict(recheck=again['covered']/again['runs'], area=data['area_nm2'], cells=cells, plan=PLAN, analysis=ANALYSIS, word=WORD, needs=NEEDS)
    text = (HERE/'dependence.in').read_text(encoding='utf8')
    if text.count('/*DATA*/null') != 1:
        raise ValueError('template needs one data mark')
    (out/'index.html').write_text(text.replace('/*DATA*/null', json.dumps(small, separators=(',', ':'), allow_nan=False)),
                                  encoding='utf8')


def save(fig, folder, name):
    fig.savefig(folder/f'{name}.png', dpi=150, metadata={'Software': None})
    fig.savefig(folder/f'{name}.svg', metadata={'Date': None, 'Creator': None})
    svg = folder/f'{name}.svg'
    svg.write_text('\n'.join(line.rstrip() for line in svg.read_text().splitlines())+'\n')
    plt.close(fig)


def figures(data, folder):
    folder.mkdir(exist_ok=True)
    plt.rcParams.update({'font.size': 11, 'svg.hashsalt': 'x'})
    conds = data['conditions']
    y = list(range(len(conds)))
    look = [('independent', 'broad', 's', 'none', -.24), ('independent', 'two-stage', 'o', 'none', -.08),
            ('replayed', 'broad', 's', None, .08), ('replayed', 'two-stage', 'o', None, .24)]
    fig, axes = plt.subplots(1, 2, figsize=(11, 5.6), sharey=True, gridspec_kw=dict(width_ratios=[1.6, 1]))
    fig.subplots_adjust(left=.31, right=.98, bottom=.1, top=.82, wspace=.06)
    for m, plan, mark, face, dy in look:
        s = [c['plans'][plan]['analyses'][m] for c in conds]
        x = [100*q['coverage']['share'] for q in s]
        err = [[x[i]-100*q['coverage']['low'] for i, q in enumerate(s)],
               [100*q['coverage']['high']-x[i] for i, q in enumerate(s)]]
        style = dict(color=COLOR[m], marker=mark, ls='none', ms=5.5, mfc=face or COLOR[m])
        axes[0].errorbar(x, [i+dy for i in y], xerr=err, capsize=2, **style,
                         label=f"{PLAN[plan]}, {'independent-record' if m == 'independent' else 'batch-aware'}")
        axes[1].plot([q['width_nm2']['q90'] if q['width_nm2']['q90'] is not None else float('nan') for q in s],
                     [i+dy for i in y], **style)
    axes[0].axvline(95, color='#56626f', lw=1, ls=':')
    axes[0].set_yticks(y, [f"{c['id']}  {NAMES[c['id']]}" for c in conds])
    axes[0].invert_yaxis()
    axes[0].set_xlabel('Simulated runs whose 95% interval holds the true area (%)')
    axes[1].set_xlabel('Width reached by 9 in 10 runs (nm²)')
    axes[1].set_xlim(0)
    for a in axes:
        a.spines[['top', 'right']].set_visible(False)
        a.grid(axis='x', color='#e3e7eb', lw=.8)
    fig.legend(*axes[0].get_legend_handles_labels(), loc='upper center', ncol=2, frameon=False)
    save(fig, folder, 'dependence')

    fig, axes = plt.subplots(1, 2, figsize=(11, 4.4), sharey=True)
    fig.subplots_adjust(left=.07, right=.98, bottom=.13, top=.9, wspace=.08)
    for a, m in zip(axes, ANALYSIS):
        for plan, mark in (('broad', 's'), ('two-stage', 'o')):
            for c in conds:
                size = 1+(c['records_per_batch']-1)*c['correlation']['within']
                wander = c['id'] == 'C7'
                s = c['plans'][plan]['analyses'][m]['coverage']
                a.plot(size, 100*s['share'], marker=mark, color=COLOR[m], mfc='none' if wander else COLOR[m], ms=7,
                       ls='none', label=PLAN[plan] if c is conds[0] else None)
                if plan == 'broad':
                    a.annotate(c['id'], (size, 100*s['share']), textcoords='offset points', xytext=(4, 5), fontsize=10)
        a.axhline(95, color='#56626f', lw=1, ls=':')
        a.set_title(ANALYSIS[m], loc='left', fontsize=11)
        a.set_xlabel('Variance of a batch count ÷ independent variance')
        a.spines[['top', 'right']].set_visible(False)
        a.grid(axis='y', color='#e3e7eb', lw=.8)
    axes[0].set_ylabel('Runs whose interval holds the true area (%)')
    axes[0].legend(frameon=False, loc='lower left')
    save(fig, folder, 'variance')


if __name__ == '__main__':
    data, runs = load()
    write_decisions(data, HERE/'dependence')
    figures(data, HERE/'figures')
    page(data, runs, HERE/'dependence')
