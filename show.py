"""Draw planner/plans.png and build planner/index.html from the saved results."""
import csv
import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from gate import KBT, UNIT

OUT = Path('planner')
STYLE = {'two-stage': ('#12685f', '-', 'Two-stage'), 'broad': ('#21324c', '--', 'Broad'),
         'narrow': ('#b13d0b', '-', 'Narrow'), 'below': ('#8a5a00', '-.', 'Displaced')}


def sorted_widths():
    out = {}
    with open(OUT/'runs.csv') as stream:
        for r in csv.DictReader(stream):
            w = float(r['high_nm2'])-float(r['low_nm2']) if r['area_nm2'] else np.inf
            out.setdefault(r['design'], []).append(w)
    return {m: np.sort(w) for m, w in out.items()}


def reach(w, points=160):
    """Width against the share of all runs. Failed runs never enter the curve."""
    good = int(np.isfinite(w).sum())
    i = np.unique(np.linspace(0, good-1, min(good, points)).astype(int))
    return [[round(float(w[j]), 4), round(100*(j+1)/len(w), 3)] for j in i]


def figure(data, widths):
    plt.rcParams.update({'font.size': 12, 'svg.hashsalt': 'x'})
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(11, 4.9), gridspec_kw=dict(width_ratios=[1.35, 1]))
    fig.subplots_adjust(left=.07, right=.975, bottom=.14, top=.91, wspace=.25)
    where = {'two-stage': (2.45, 74), 'broad': (4.6, 90), 'narrow': (34, 22), 'below': (6.6, 14)}
    for m, (c, dash, label) in STYLE.items():
        q = np.array(reach(widths[m], 2000))
        ax.plot(q[:, 0], q[:, 1], dash, color=c, lw=2.2)
        ax.text(*where[m], label, color=c, weight='bold', ha='right' if m == 'two-stage' else 'left')
        lost = data['designs'][m]['failure']['share']*100
        if lost:
            ax.plot([q[-1, 0], 400], [q[-1, 1]]*2, ':', color=c, lw=1.2)
            ax.text(400, q[-1, 1]+1.5, f'{lost:.0f}% no estimate', color=c, ha='right', fontsize=10.5)
        rows = data['by_offset'][m]
        x = [np.mean(r['offset']) for r in rows]
        y = np.array([[100*r['failure'][s] for s in ('share', 'low', 'high')] for r in rows]).T
        bx.errorbar(x, y[0], [y[0]-y[1], y[2]-y[0]], fmt='o'+dash, color=c, lw=1.8, ms=5, capsize=2)
    ax.set(xscale='log', xlim=(.6, 420), ylim=(0, 104), xlabel='Width of the 95% interval (nm²)')
    ax.set_xticks([1, 3, 10, 30, 100, 300], ['1', '3', '10', '30', '100', '300'])
    ax.minorticks_off()
    ax.set_title('Runs that reach this width (% of all runs)', loc='left', fontsize=12.5)
    bx.set(xlim=(-2.05, 2.05), ylim=(-3, 104), xlabel='True midpoint minus expected (mN/m)')
    bx.set_title('Runs with no estimate (%)', loc='left', fontsize=12.5)
    bx.text(-1.95, 4, 'Two-stage and\nbroad: none', color='#21324c', fontsize=10.5)
    for a in (ax, bx):
        a.spines[['top', 'right']].set_visible(False)
        a.grid(axis='y', color='#e3e7eb', lw=.8)
        a.set_axisbelow(True)
    fig.savefig(OUT/'plans.png', dpi=140, metadata={'Software': None})
    plt.close(fig)


def page(data, widths):
    grid = json.loads((OUT/'grid.json').read_text())
    small = {q: data[q] for q in ('area_nm2', 'setting', 'designs', 'by_offset', 'misfit')}
    small.update(logit=KBT/UNIT, reach={m: reach(w) for m, w in widths.items()})
    text = Path('planner.in').read_text(encoding='utf8')
    for mark, value in (('/*GRID*/null', grid), ('/*RESULTS*/null', small)):
        if text.count(mark) != 1:
            raise ValueError(f'template needs one {mark}')
        text = text.replace(mark, json.dumps(value, separators=(',', ':'), allow_nan=False))
    (OUT/'index.html').write_text(text, encoding='utf8')


if __name__ == '__main__':
    data, widths = json.loads((OUT/'results.json').read_text()), sorted_widths()
    figure(data, widths)
    page(data, widths)
