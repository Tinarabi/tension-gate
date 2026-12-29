"""Draw the charts of the report and the article from the saved results. Run from the repository root: python report/figures.py

Calculations made for this report are marked so in data/DATA.md. They use the study's own code and saved seeds.
"""
import csv
import gzip
import json
import sys
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from scipy.special import expit, ndtri
from scipy.stats import multivariate_normal, norm
import designs as D
import formulas
import phase4 as P
from plotstyle import FAINT, INK, MARK, MODEL, RUN, SOFT, figure, table
from hand import GREY, PALE, calm, heading, lettering, note, ring, save, sheet, words, pointer
from plotstyle import save as plain


def js(name):
    return json.loads((ROOT/name).read_text(encoding='utf8'))


def rows(name):
    with (gzip.open(ROOT/name, 'rt') if name.endswith('.gz') else (ROOT/name).open()) as stream:
        return list(csv.DictReader(stream))


DATA = js('dependence/results.json')
SETTINGS = js('dependence/settings.json')
RUNS = rows('dependence/runs.csv.gz')
CONDS = {c['id']: c for c in DATA['conditions']}
AREA = SETTINGS['area_nm2']
SHORT = dict(C1='No memory', C2='Weak Markov', C3='Strong Markov', C4='Latent, batches of 5',
             C5='Alternating', C6='Fast and slow', C7='Wandering midpoint')
ROWS = [f'{c}  {n}' for c, n in SHORT.items()]
PLANS = {'broad': 'Broad scan', 'two-stage': 'Two-stage plan'}
AN = {'independent': ('records counted as independent', SOFT, 's'), 'replayed': ('batch-aware', RUN, 'o')}


def cell(c, p, m):
    return CONDS[c]['plans'][p]['analyses'][m]


def part(c, p):
    return [r for r in RUNS if (r['condition'], r['plan']) == (c, p)]


def column(c, p, name):
    return np.array([float(r[name]) for r in part(c, p)])


def share(k, n):
    return 100*k/n


def half_up(k, n):
    """Percent with one decimal, halves up, as the study's pages round."""
    return (2000*int(k)+int(n))//(2*int(n))/10


def legend(fig, ax, ncol=2, size=11):
    fig.legend(*ax.get_legend_handles_labels(), loc='outside lower center', ncol=ncol, fontsize=size)


# ---- one saved run ---------------------------------------------------------
def picked():
    """The first run of C6, two-stage, in saved order, that only the batch-aware interval gets right."""
    for r in part('C6', 'two-stage'):
        a = float(r['independent_low_nm2']) <= AREA <= float(r['independent_high_nm2'])
        b = float(r['replayed_low_nm2']) <= AREA <= float(r['replayed_high_nm2'])
        if b and not a:
            return r
    raise RuntimeError('no such run')


def one_run_values():
    r = picked()
    ci = [c['id'] for c in SETTINGS['conditions']].index('C6')
    stages = P.stages(formulas, SETTINGS['conditions'][ci], ci, 'two-stage', int(r['run_seed']), AREA)
    made = P.one(formulas, SETTINGS['conditions'][ci], ci, 'two-stage', int(r['run_seed']), AREA,
                 ('independent', 'replayed'), 0)
    for m in ('independent', 'replayed'):
        for q in ('area', 'low', 'high'):
            assert abs(made['fits'][m][q]-float(r[f'{m}_{q}_nm2'])) < 1e-4
    dots = [dict(stage=s+1, tension_mN_m=round(float(x[i]), 4), batch=j+1, open=int(k[i, j]), records=m)
            for s, (x, k, m) in enumerate(stages) for i in range(len(x)) for j in range(k.shape[1])]
    fit = made['fits']['independent']
    return r, dots, fit, made


def one_run(article=False):
    r, dots, fit, made = one_run_values()
    energy = fit['energy']
    x = np.linspace(5.5, 14.5, 300)
    curve = expit(x*fit['area']/D.LOGIT-energy)
    true = D.truth(made['offset'], AREA)(x)
    name = 'a04-one-run' if article else '04-one-run'
    fig, axes = (calm if article else figure)(9.4 if not article else 7.4, 4.6 if not article else 3.8, cols=2,
                                             gridspec_kw={'width_ratios': [1.75, 1]})
    ax, bx = axes
    seen = {}
    for d in dots:
        key = (d['stage'], d['tension_mN_m'], d['open'])
        seen[key] = seen.get(key, 0)+1
    for (stage, t, k), count in seen.items():
        for i in range(count):
            ax.plot(t+.085*(i-(count-1)/2), k/10, 'o', ms=4.2, color=RUN if stage == 2 else GREY, mec='none')
    ax.plot(x, curve, color=MODEL, lw=2)
    ax.plot(x, true, color=INK, lw=1, ls='--')
    ax.set(xlim=(5.5, 14.5), ylim=(-.05, 1.1), xlabel='Tension (mN/m)', ylabel='Open share of one batch')
    for i, (m, label) in enumerate((('independent', 'independent'), ('replayed', 'batch-aware'))):
        lo, hi = made['fits'][m]['low'], made['fits'][m]['high']
        colour = MODEL if m == 'independent' else RUN
        bx.plot([lo, hi], [1-i]*2, color=colour, lw=4, solid_capstyle='butt')
        bx.plot(fit['area'], 1-i, 'o', color='white', mec=colour, mew=2, ms=8)
        bx.text((lo+hi)/2, 1-i+.14, label, ha='center', fontsize=10, color=colour)
        bx.text((lo+hi)/2, 1-i-.22, f'{lo:.2f} to {hi:.2f}', ha='center', fontsize=10, color=colour)
    bx.axvline(AREA, color=INK, lw=1, ls='--')
    bx.set(yticks=[], ylim=(-.6, 1.75), xlim=(min(made['fits']['replayed']['low'], AREA)-.8, made['fits']['replayed']['high']+.8),
           xlabel='Effective area (nm²)')
    bx.spines['left'].set_visible(False)
    bx.grid(False)
    bx.text(AREA+.18, 1.6, 'true area', ha='left', fontsize=10, color=INK)
    if article:
        ax.text(5.7, .93, 'one dot per batch\ngrey: pilot\nblue: second stage', fontsize=10.5, color=INK, va='top')
        ax.text(14.4, .22, 'fitted curve', color=MODEL, ha='right', fontsize=10)
        ax.text(14.4, .12, 'true curve, dashed', color=INK, ha='right', fontsize=10)
        plain(fig, name)
    else:
        ax.set_title('Batches scatter widely about the curve')
        bx.set_title('One interval misses')
        ax.grid(False)
        note(ax, 'grey dots: pilot\nblue dots: the\nother batches', (.15, .76))
        note(ax, 'orange: fitted curve', (.8, .48), color=MODEL)
        note(ax, 'dashed: true curve', (.8, .34))
        save(fig, name)
        table('04-one-run', dots)
        table('04-one-run-intervals', [dict(analysis=m, area_nm2=round(made['fits'][m]['area'], 4),
                                            low_nm2=round(made['fits'][m]['low'], 4), high_nm2=round(made['fits'][m]['high'], 4),
                                            true_area_nm2=AREA, fitted_energy_kBT=round(float(energy), 5),
                                            midpoint_mN_m=round(10+made['offset'], 5), run_seed=r['run_seed'])
                                       for m in ('independent', 'replayed')])


# ---- what the memory does to records ---------------------------------------
def records():
    """Made for this report: records at open probability one half, from the generators' own functions."""
    rng = np.random.default_rng(2)
    out, fig_rows = [], []
    for c in ('C1', 'C2', 'C3', 'C4', 'C5', 'C6'):
        cond = CONDS[c]
        m, a = cond['records_per_batch'], cond['parameters']
        count = 60//m
        p = np.full(count, .5)
        if c == 'C1':
            y = rng.random((count, m)) < .5
        elif c in ('C2', 'C3', 'C5'):
            y = P.chain(rng, p, m, a['r'])
        elif c == 'C4':
            y = formulas.latent(rng, count, m, a['phi']) < 0
        else:
            y = (a['w']**.5*formulas.latent(rng, count, m, a['phi_slow'])
                 + (1-a['w'])**.5*formulas.latent(rng, count, m, a['phi_fast'])) < 0
        fig_rows.append(y)
        out += [dict(condition=c, batch=j+1, record=i+1, open=int(y[j, i])) for j in range(count) for i in range(m)]
    fig, ax = figure(9.4, 4.8)
    widest = 0.
    for row, (c, y) in enumerate(zip(SHORT, fig_rows)):
        at = 0.
        for batch in y:
            for bit in batch:
                ax.add_patch(Rectangle((at, row-.33), .86, .66, color=RUN if bit else 'white', ec=RUN, lw=.8))
                at += 1
            at += 1.4
        widest = max(widest, at)
    ax.set(xlim=(-.5, widest), ylim=(5.6, -.7), yticks=range(6), yticklabels=ROWS[:6], xticks=[],
           title='With memory, neighbours agree: open runs together')
    ax.grid(False)
    for s in ('left', 'bottom'):
        ax.spines[s].set_visible(False)
    ax.set_xlabel('60 records in a row, open probability one half. Filled: open.')
    save(fig, '05-records')
    table('05-records', out)


def pair_correlation(c, p):
    """Exact mean correlation of two records of one batch at open probability p."""
    cond = CONDS[c]
    m, a = cond['records_per_batch'], cond['parameters']
    lags = np.arange(1, m)
    weight = 2*(m-lags)/(m*(m-1))
    if c in ('C2', 'C3', 'C5'):
        r = max(a['r'], -min(p/(1-p), (1-p)/p))
        return float(weight@r**lags)
    if c == 'C1':
        return 0.
    if c == 'C4':
        latent = a['phi']**lags
    else:
        latent = a['w']*a['phi_slow']**lags+(1-a['w'])*a['phi_fast']**lags
    z = ndtri(p)
    both = np.array([multivariate_normal.cdf([z, z], cov=[[1, q], [q, 1]]) for q in latent])
    return float(weight@((both-p*p)/(p*(1-p))))


def correlation():
    """Made for this report: exact correlation from each formula."""
    ps = np.round(np.linspace(.02, .98, 49), 4)
    out = [dict(open_probability=float(p), **{c: round(pair_correlation(c, float(p)), 5) for c in ('C1', 'C2', 'C3', 'C4', 'C5', 'C6')})
           for p in ps]
    fig, ax = figure(9, 4.6)
    for c, colour, ls in (('C1', GREY, ':'), ('C2', SOFT, '-'), ('C3', RUN, '-'), ('C4', RUN, '--'), ('C5', GREY, '-'), ('C6', INK, '-')):
        y = [o[c] for o in out]
        ax.plot(ps, y, color=colour, ls=ls, lw=2)
        at = dict(C1=(1.005, .001), C2=(1.005, .024), C3=(1.005, .139), C4=(.62, .297), C5=(1.005, -.022), C6=(1.005, .097))[c]
        ax.text(*at, f'{c} {SHORT[c].split(",")[0].lower().replace("markov", "Markov")}', fontsize=10.5,
                color=colour if colour != GREY else SOFT, va='center')
    ax.set(xlim=(0, 1.2), xticks=np.arange(0, 1.01, .2), xlabel='Probability that the channel is open',
           ylabel='Correlation of two records in a batch', title='The memory differs between tensions', ylim=(-.06, .315))
    ax.grid(False)
    ax.spines['bottom'].set_bounds(0, 1)
    ax.axvline(.5, color=MARK, lw=1.2, ls='--')
    note(ax, 'the study quotes\nthe value here', (.24, .28), (.495, .07), MARK, bend=.15)
    save(fig, '06-correlation')
    table('06-correlation', out)


# ---- rain of intervals -----------------------------------------------------
def rain(article=False):
    c, p, shown = 'C6', 'two-stage', 60 if article else 100
    pick = part(c, p)[:shown]
    name = 'a09-intervals' if article else '09-intervals'
    fig, axes = (calm(7.4, 4.3, cols=2, sharey=True, sharex=True) if article
                 else figure(9.4, 6.4, cols=2, sharey=True, sharex=True))
    out = []
    for ax, (m, title) in zip(axes, (('independent', 'Records counted as independent'), ('replayed', 'Batch-aware'))):
        missed = 0
        for i, r in enumerate(pick):
            lo, hi = float(r[m+'_low_nm2']), float(r[m+'_high_nm2'])
            hit = lo <= AREA <= hi
            missed += not hit
            ax.plot([lo, hi], [i, i], color=RUN if hit else MODEL, lw=1.3 if article else 1.5, solid_capstyle='butt')
            out.append(dict(analysis=m, run=i+1, run_seed=r['run_seed'], low_nm2=lo, high_nm2=hi, holds=int(hit)))
        s = cell(c, p, m)['coverage']
        ax.plot([AREA, AREA], [shown, -2.6], color=INK, lw=1, ls='--', zorder=1)
        ax.set(ylim=(shown+.5, -4), xlim=(3.4, 16.5), yticks=[], xlabel='Effective area (nm²)')
        ax.grid(False)
        ax.spines['left'].set_visible(False)
        ax.set_title(f'{title}\n{missed} of {shown} miss', fontsize=11 if article else 12,
                     color=INK, fontweight='normal' if article else 'semibold', loc='left')
        ax.text(.98, .03, f'all {s["of"]:,} runs:\n{share(s["count"], s["of"]):.1f}% hold', transform=ax.transAxes,
                ha='right', va='bottom', fontsize=10, color=INK)
    if article:
        axes[0].text(AREA+.25, -2.4, 'true area', fontsize=10.5, color=INK, va='center')
        plain(fig, name)
    else:
        fig.suptitle('The narrow intervals miss about one time in five', x=.01, ha='left', fontsize=17,
                     fontproperties=lettering(19))
        for ax in axes:
            ax.set_ylim(shown+.5, -7)
            note(ax, 'true area', (.45, .975), color=INK)
        fig.supxlabel('orange: the interval misses the true area', fontproperties=lettering(14), color=MODEL)
        save(fig, name)
        table('09-intervals', out)


# ---- the main result -------------------------------------------------------
def coverage_rows():
    out = []
    for c in SHORT:
        for p in PLANS:
            for m in AN:
                s = cell(c, p, m)
                v = s['coverage']
                out.append(dict(condition=c, name=SHORT[c], plan=p, analysis=m, covered=v['count'], runs=v['of'],
                                share_percent=round(share(v['count'], v['of']), 3), low_percent=round(100*v['low'], 3),
                                high_percent=round(100*v['high'], 3), verdict=s['verdict']))
    return out


def main_result(article=False):
    out = coverage_rows()
    name = 'a10-coverage' if article else '10-coverage'
    fig, axes = (calm(7.4, 3.7, cols=2, sharey=True) if article else figure(9.4, 5.2, cols=2, sharey=True))
    for ax, (p, title) in zip(axes, PLANS.items()):
        for i, c in enumerate(SHORT):
            values = {m: share(cell(c, p, m)['coverage']['count'], 2048) for m in AN}
            ax.plot(list(values.values()), [i, i], color=PALE, lw=2.5, zorder=1)
            for m, (label, colour, mark) in AN.items():
                ax.plot(values[m], i, mark, color=colour, ms=7.5 if m == 'replayed' else 7, label=label if not i else None, zorder=3)
            low = values['independent']
            if low < 90:
                ax.annotate(f'{low:.1f}', (low, i), xytext=(-8, 0), textcoords='offset points', ha='right', va='center',
                            fontsize=10.5, color=INK)
        ax.axvline(95, color=INK, lw=1, ls='--', zorder=2)
        ax.set(xlim=(22, 101), xticks=[40, 60, 80, 95], xlabel='Runs holding the true area (%)', yticks=range(7),
               yticklabels=ROWS, ylim=(6.6, -.6))
        if article:
            heading(ax, title)
            ax.spines['left'].set_visible(False)
            ax.tick_params(axis='y', length=0)
        else:
            ax.set_title(title)
    if article:
        legend(fig, axes[0], size=10)
        plain(fig, name)
    else:
        fig.suptitle('Without the batches, memory costs coverage', x=.01, ha='left', fontproperties=lettering(19))
        for ax in axes:
            ax.grid(False)
        note(axes[0], 'the dashed line\nis the promise', (.45, .82), (94.4, 1.5), INK, bend=.12)
        note(axes[0], 'C7: batches linked\nand curve flattened,\nboth analyses fail', (.4, .43), (68.5, 5.75), MODEL, bend=-.2)
        legend(fig, axes[0])
        save(fig, name)
        table('10-coverage', out)


def rule():
    """The batch-aware interval against the rule fixed in advance, in the twelve cells with independent batches."""
    out = []
    fig, ax = figure(9.4, 5.4)
    i = 0
    ticks = []
    for c in list(SHORT)[:6]:
        for p in PLANS:
            s = cell(c, p, 'replayed')
            v = s['coverage']
            wide = s['verdict'] == 'too conservative'
            colour = MODEL if wide else RUN
            ax.plot([100*v['low'], 100*v['high']], [i, i], color=colour, lw=2.2)
            ax.plot(share(v['count'], v['of']), i, 'D' if wide else 'o', color=colour, ms=6.5,
                    label=('too wide: the whole bar lies above 95%' if wide else 'passes') if (wide, c, p) in ((True, 'C1', 'two-stage'), (False, 'C1', 'broad')) else None)
            ticks.append(f'{c}  {PLANS[p].lower()}')
            out.append(dict(condition=c, plan=p, share_percent=round(share(v['count'], v['of']), 3),
                            low_percent=round(100*v['low'], 3), high_percent=round(100*v['high'], 3), verdict=s['verdict']))
            i += 1
        i += .5
    ys = [k+.5*(k//2) for k in range(12)]
    ax.axvline(95, color=INK, lw=1, ls='--')
    ax.axvline(93, color=SOFT, lw=1, ls=':')
    ax.set(xlim=(91, 99), yticks=ys, yticklabels=ticks, ylim=(ys[-1]+.8, -2.4), xlabel='Runs holding the true area (%), with exact 95% interval',
           title='Eight cells pass, four are wider than needed')
    note(ax, 'floor: 93%', (.1, .965), (93, -.9), SOFT, bend=-.2)
    note(ax, 'the promise: 95%', (.7, .965), (95, -.9), INK, bend=.2)
    legend(fig, ax)
    save(fig, '11-rule')
    table('11-rule', out)


# ---- why -------------------------------------------------------------------
def variance():
    """Made for this report: the textbook value beside the saved coverage."""
    f = np.linspace(.6, 3.45, 200)
    model = 100*(2*norm.cdf(1.959964/np.sqrt(f))-1)
    out = []
    fig, ax = figure(9.4, 5)
    ax.plot(f, model, color=MODEL, lw=2, label='textbook value, from the factor alone')
    for c in SHORT:
        inflation = 1+(CONDS[c]['records_per_batch']-1)*CONDS[c]['correlation']['within']
        for p in PLANS:
            y = share(cell(c, p, 'independent')['coverage']['count'], 2048)
            linked = c == 'C7'
            ax.plot(inflation, y, 's' if p == 'broad' else '^', color=RUN, mfc='white' if linked else RUN, mew=1.8, ms=8,
                    ls='', label=(PLANS[p].lower()+', simulated') if c == 'C1' else None)
            out.append(dict(condition=c, plan=p, variance_factor=round(inflation, 4), coverage_percent=round(y, 3),
                            textbook_percent=round(float(100*(2*norm.cdf(1.959964/np.sqrt(inflation))-1)), 3), batches_linked=int(linked)))
        place = dict(C1=(1.0, 99.3), C2=(1.19, 90.5), C3=(2.25, 75.5), C4=(2.12, 90.8), C5=(.66, 92.4), C6=(3.22, 84.3), C7=(3.93, 41))[c]
        if c != 'C7':
            ax.text(*place, c, ha='center', va='center', fontsize=11, color=INK)
    seven = 1+9*CONDS['C7']['correlation']['within']
    ax.text(seven+.13, 34, 'C7', fontsize=11, color=INK, va='center')
    ax.axhline(95, color=INK, lw=1, ls='--')
    ax.set(xlim=(.45, 4.35), ylim=(27, 102), xlabel='Variance factor of a batch count, 1 + (m − 1) × correlation',
           ylabel='Independent-record interval holds (%)', title='The more a batch count varies, the more it misses')
    note(ax, 'C7 lies far below:\nits fit is also off centre', (.72, .2), (seven-.04, 35.5), INK, bend=.15)
    ax.grid(False)
    note(ax, 'latent memory is weaker\naway from half open', (.75, .47), (3.24, 76.5), INK, bend=.2)
    legend(fig, ax, 3)
    save(fig, '12-variance')
    table('12-variance', out)


def found():
    """What the batch-aware analysis estimates, run by run."""
    out = []
    fig, ax = figure(9.4, 4.8)
    for i, c in enumerate(SHORT):
        for p, dy, colour in (('broad', -.17, RUN), ('two-stage', .17, SOFT)):
            v = column(c, p, 'found_correlation')
            q = np.quantile(v, [.05, .5, .95])
            ax.plot(q[[0, 2]], [i+dy]*2, color=colour, lw=2.5, label=(PLANS[p].lower()+': middle 90% of runs, dot at the median') if not i else None)
            ax.plot(q[1], i+dy, 'o', color=colour, ms=6)
            out.append(dict(condition=c, plan=p, q05=round(float(q[0]), 5), median=round(float(q[1]), 5), q95=round(float(q[2]), 5),
                            mean=round(float(v.mean()), 5), value_at_half=round(CONDS[c]['correlation']['within'], 5)))
        ax.plot([CONDS[c]['correlation']['within']]*2, [i-.36, i+.36], color=INK, lw=2.2, label='value at half open' if not i else None)
    ax.axvline(0, color=SOFT, lw=1, ls=':')
    ax.set(yticks=range(7), yticklabels=ROWS, ylim=(6.7, -.7), xlim=(-.1, .47), xlabel='Correlation estimated from the batches of one run',
           title='One experiment pins down its own memory only roughly')
    legend(fig, ax, 2, 10.5)
    save(fig, '13-found')
    table('13-found', out)


# ---- the price -------------------------------------------------------------
def widths(article=False):
    name = 'a14-width' if article else '14-width'
    fig, axes = (calm(7.4, 3.7, cols=2, sharey=True, sharex=True) if article else figure(9.4, 5.2, cols=2, sharey=True, sharex=True))
    out = []
    for ax, (p, title) in zip(axes, PLANS.items()):
        for i, c in enumerate(SHORT):
            for m, (label, colour, mark) in AN.items():
                s = cell(c, p, m)['width_nm2']
                y = i+(-.17 if m == 'independent' else .17)
                ax.plot([s['q50'], s['q90']], [y, y], color=colour, lw=2)
                ax.plot(s['q50'], y, mark, color=colour, ms=6, label=label if not i else None)
                ax.plot(s['q90'], y, '|', color=colour, ms=9, mew=2)
                out.append(dict(condition=c, plan=p, analysis=m, median_nm2=round(s['q50'], 4), nine_in_ten_nm2=round(s['q90'], 4)))
        ax.set(xlim=(2, 9), xlabel='Width of the 95% interval (nm²)', yticks=range(7), yticklabels=ROWS, ylim=(6.6, -.6))
        if article:
            heading(ax, title)
            ax.spines['left'].set_visible(False)
            ax.tick_params(axis='y', length=0)
        else:
            ax.set_title(title)
    if article:
        legend(fig, axes[0], size=10)
        plain(fig, name)
    else:
        fig.suptitle('Counting the memory costs width', x=.01, ha='left', fontproperties=lettering(19))
        for ax in axes:
            ax.grid(False)
        note(axes[1], 'symbol: median\ntick: nine runs in ten', (.7, .9), (3.45, .25), INK, bend=-.2)
        legend(fig, axes[0])
        save(fig, name)
        table('14-width', out)


# ---- the failure -----------------------------------------------------------
def flattened():
    import attenuation
    return attenuation.projected()


def areas():
    bins = np.arange(3, 16.01, .25)
    out = []
    fig, axes = figure(9.4, 5.2, rows=2, sharex=True, sharey=True)
    for ax, c, title, colour in ((axes[0], 'C1', 'C1, no memory: fitted areas sit on the true area', RUN),
                                 (axes[1], 'C7', 'C7, wandering midpoint: the whole cloud is shifted', RUN)):
        v = column(c, 'broad', 'independent_area_nm2')
        h, _ = np.histogram(v, bins)
        ax.bar(bins[:-1], 100*h/len(v), width=.23, align='edge', color=colour, alpha=.8)
        ax.axvline(AREA, color=INK, lw=1.2, ls='--')
        ax.set(title=title, ylabel='Runs (%)', xlim=(3, 14), ylim=(0, 17))
        out += [dict(condition=c, plan='broad', from_nm2=float(a), to_nm2=float(a)+.25, runs=int(n)) for a, n in zip(bins[:-1], h)]
    axes[1].axvline(flattened(), color=MODEL, lw=1.8)
    axes[1].set_xlabel('Fitted effective area (nm²), broad scan')
    note(axes[0], 'true area 8.28', (.66, .8), (AREA, 14), INK, bend=.2)
    for ax in axes:
        ax.grid(False)
    note(axes[1], 'model curve through\nthe averaged\nprobability: 6.0', (.13, .72), (flattened()-.05, 14), MODEL, bend=-.2)
    note(axes[1], f'mean of the fits is\n{-cell("C7", "broad", "independent")["bias_nm2"]["mean"]:.1f} below the truth', (.7, .7), (7.75, 5.2), INK, bend=.2)
    save(fig, '16-areas')
    table('16-areas', out)


def values(article=False):
    grid = np.round(np.arange(3, 14.001, .05), 3)
    lines = {}
    for c in ('C1', 'C7'):
        for m in AN:
            lo, hi = column(c, 'broad', m+'_low_nm2'), column(c, 'broad', m+'_high_nm2')
            lines[c, m] = 100*((lo[:, None] <= grid) & (grid <= hi[:, None])).mean(0)
    name = 'a17-values' if article else '17-values'
    fig, ax = (calm(7.4, 3.5) if article else figure(9.4, 4.8))
    ax.plot(grid, lines['C1', 'independent'], color=GREY, lw=1.6, ls='--')
    ax.plot(grid, lines['C7', 'independent'], color=SOFT, lw=2)
    ax.plot(grid, lines['C7', 'replayed'], color=RUN, lw=2.4)
    ax.axvline(AREA, color=INK, lw=1, ls='--')
    ax.axvline(6.6, color=MARK, lw=1.4)
    ax.set(xlim=(3, 14), ylim=(0, 104), xlabel='A value of the area (nm²)', ylabel='Intervals holding that value (%)')
    if article:
        ax.text(AREA+.12, 101, 'true area', fontsize=10, color=INK)
        ax.text(6.48, 101, '6.6', fontsize=10, color=MARK, ha='right')
        ax.text(9.55, 79, 'no memory', fontsize=10, color=SOFT)
        ax.text(4.95, 76, 'wander,\nbatch-aware', fontsize=10, color=RUN, ha='right')
        ax.text(7.45, 9, 'wander,\nindependent', fontsize=10, color=SOFT, ha='center')
        plain(fig, name)
    else:
        ax.set_title('With a wandering midpoint the intervals surround another value')
        ax.grid(False)
        ax.set_ylim(0, 124)
        ax.spines['left'].set_bounds(0, 100)
        ax.set_yticks(range(0, 101, 20))
        note(ax, 'true area', (.66, .93), (AREA, 104), INK, bend=.15)
        note(ax, f'6.6: {lines["C7", "replayed"][np.argmin(abs(grid-6.6))]:.1f}% of the\nbatch-aware intervals', (.15, .91), (6.55, 108), MARK, bend=-.15)
        note(ax, 'no memory,\nfor comparison', (.85, .6), (10.4, float(lines['C1', 'independent'][np.argmin(abs(grid-10.4))])), SOFT, bend=.2)
        note(ax, 'batch-aware', (.085, .5), (4.75, float(lines['C7', 'replayed'][np.argmin(abs(grid-4.75))])), RUN, bend=-.2)
        note(ax, 'independent', (.37, .09), (7.45, float(lines['C7', 'independent'][np.argmin(abs(grid-7.45))])), SOFT, bend=.2)
        save(fig, name)
        table('17-values', [dict(value_nm2=float(v), no_memory_independent=round(float(lines['C1', 'independent'][i]), 3),
                                 wander_independent=round(float(lines['C7', 'independent'][i]), 3),
                                 wander_batch_aware=round(float(lines['C7', 'replayed'][i]), 3)) for i, v in enumerate(grid)])


# ---- the earlier batch study -----------------------------------------------
def batches():
    old = js('batches/results.json')

    def get(cond, plan, size, rho, m):
        for s in old['main']+old['controls']:
            if (s['condition'], s['plan'], s['batch_size'], s['correlation']) == (cond, plan, size, rho):
                return s['analyses'][m]['coverage']
        raise KeyError((cond, plan, size, rho, m))
    out = []
    fig, axes = figure(9.4, 4.8, cols=2, gridspec_kw={'width_ratios': [1, 1.05]})
    ax, bx = axes
    for p, ls, mark in (('broad', '-', 's'), ('two-stage', '--', '^')):
        for m, (label, colour, _) in AN.items():
            y = [share(get('main', p, 10, r, m)['count'], 2000) for r in (0., .02, .1)]
            ax.plot([0, 1, 2], y, ls=ls, marker=mark, color=colour, label=f'{label}, {PLANS[p].lower()}')
            out += [dict(panel='correlation', case='batches of 10', plan=p, analysis=m, correlation=r, share_percent=round(v, 3), runs=2000)
                    for r, v in zip((0., .02, .1), y)]
    ax.axhline(95, color=INK, lw=1, ls=':')
    ax.set(xticks=[0, 1, 2], xticklabels=['0', '0.02', '0.1'], ylim=(50, 100), xlim=(-.15, 2.15), xlabel='Correlation in a batch of 10',
           ylabel='Runs holding the true area (%)', title='Told the batches, it holds')
    cases = [('one batch per tension,\nindependent interval', 'main', 0, .1, 'independent', 2000),
             ('real batches split into\nfalse ones, batch-aware', 'one batch labelled as several', 0, .1, 'replayed', 1000),
             ('twice the area,\nbatch-aware', 'twice the area', 10, .1, 'replayed', 1000)]
    for i, (label, cond, size, rho, m, n) in enumerate(cases):
        for p, dy, mark in (('broad', -.14, 's'), ('two-stage', .14, '^')):
            v = half_up(get(cond, p, size, rho, m)['count'], n)
            bx.plot(v, i+dy, mark, color=MODEL, ms=9)
            bx.text(v+2.2, i+dy, f'{v:.1f}', va='center', fontsize=10.5)
            out.append(dict(panel='failures', case=label.replace('\n', ' '), plan=p, analysis=m, correlation=rho, share_percent=round(v, 3), runs=n))
    bx.axvline(95, color=INK, lw=1, ls=':')
    bx.set(yticks=range(3), yticklabels=[c[0] for c in cases], xlim=(40, 110), ylim=(2.55, -.9), xticks=[50, 70, 95],
           xlabel='Runs holding the true area (%)', title='Where it breaks, at 0.1')
    note(bx, 'square: broad scan\ntriangle: two-stage', (.3, .9), None, SOFT)
    legend(fig, ax, 2, 10)
    save(fig, '19-batches')
    table('19-batches', out)


def second_route():
    check = js('dependence/independent.json')
    again = js('dependence/recheck.json')
    out = []
    fig, ax = figure(9.4, 4.8)
    for i, r in enumerate(check):
        p, q, n = r['covered']/r['runs'], r['study_share'], 2048
        for value, count, dy, colour, label in ((q, n, -.15, RUN, 'study'), (p, r['runs'], .15, SOFT, 'separate code, new numbers')):
            se = np.sqrt(value*(1-value)/count)
            ax.plot([100*(value-1.96*se), 100*(value+1.96*se)], [i+dy]*2, color=colour, lw=2)
            ax.plot(100*value, i+dy, 'o', color=colour, ms=5.5, label=label if not i else None)
        out.append(dict(condition=r['condition'], plan=r['plan'], analysis=r['analysis'], study_percent=round(100*q, 3), study_runs=n,
                        separate_percent=round(100*p, 3), separate_runs=r['runs'], difference_in_se=round(r['difference_in_se'], 3)))
    at = 2
    v = again['covered']/again['runs']
    se = np.sqrt(v*(1-v)/again['runs'])
    ax.plot([100*(v-1.96*se), 100*(v+1.96*se)], [at+.4]*2, color=MARK, lw=2.5)
    ax.plot(100*v, at+.4, 'D', color=MARK, ms=6, label="study's code, 8000 more runs")
    out.append(dict(condition='C3', plan='two-stage', analysis='independent', study_percent=round(100*v, 3), study_runs=again['runs'],
                    separate_percent='', separate_runs='', difference_in_se=''))
    ticks = [f"{r['condition']}  {PLANS[r['plan']].lower()}, {'independent' if r['analysis'] == 'independent' else 'batch-aware'}" for r in check]
    ax.set(yticks=range(8), yticklabels=ticks, ylim=(7.6, -.6), xlim=(25, 100), xlabel='Runs holding the true area (%), with 95% interval of the share',
           title='A second program agrees in seven of eight cells')
    ax.grid(False)
    note(ax, 'one high draw:\nthe further runs\nside with the\nseparate code', (.42, .42), (78.3, 2.25), INK, bend=-.2)
    legend(fig, ax, 3, 10.5)
    save(fig, '20-second-route')
    table('20-second-route', out)


def planner():
    p = js('planner/results.json')
    names = [('two-stage', 'pilot, then 450'), ('broad', 'broad, 7 to 13'), ('span', 'stored, 7.5 to 12.5'),
             ('narrow', 'stored, 9.92 to 10.08'), ('above', 'stored, 11.7 to 14'), ('below', 'stored, 6 to 8.3')]
    out = []
    fig, axes = figure(9.4, 4.4, cols=2, sharey=True)
    ax, bx = axes
    for i, (key, label) in enumerate(names):
        d = p['designs'][key]
        q, fail = d['width_all_nm2']['q90'], d['failure']
        if q is None:
            ax.text(.15, i, 'not reached', va='center', fontsize=11, color=MODEL)
        else:
            ax.barh(i, q, .5, color=RUN)
            ax.text(q+.12, i, f'{q:.2f}', va='center', fontsize=11)
        v = half_up(fail['count'], fail['of'])
        bx.barh(i, v, .5, color=MODEL)
        bx.text(v+.8, i, f'{v:.1f}', va='center', fontsize=11)
        out.append(dict(plan=key, width_nine_in_ten_nm2='' if q is None else round(q, 4), no_estimate_percent=round(v, 3), runs=fail['of']))
    ax.set(yticks=range(6), yticklabels=[n[1] for n in names], ylim=(5.6, -.6), xlim=(0, 4.6), xlabel='Width nine runs in ten stay below (nm²)',
           title='Spread the tensions')
    bx.set(xlim=(0, 42), xlabel='Runs with no estimate (%)', title='or lose the answer')
    ax.grid(False)
    bx.grid(False)
    note(bx, 'independent records\nassumed throughout', (.66, .9), None, SOFT)
    save(fig, '21-planner')
    table('21-planner', out)


# ---- the article's idea picture --------------------------------------------
def a_idea():
    rho = CONDS['C3']['correlation']['within']
    fig, ax = sheet(7.4, 2.7)
    words(ax, 2, 24, 'Ten independent records', ha='left', size=11)
    y = np.random.default_rng(3).random(10) < .5
    batch = P.chain(np.random.default_rng(24), np.array([.5]), 10, CONDS['C3']['parameters']['r'])[0]
    for i in range(10):
        for row, bits in ((19.5, y), (9.5, batch)):
            ax.add_patch(Rectangle((2+i*3.6, row-1.3), 2.6, 2.6, fc=RUN if bits[i] else 'white', ec=RUN, lw=1))
    words(ax, 2, 14, 'Ten records of one batch with strong memory', ha='left', size=11)
    ax.plot([42, 42], [6.5, 22.5], color=PALE, lw=1)
    words(ax, 45, 19.5, 'worth ten', ha='left', size=11)
    words(ax, 45, 9.5, f'worth about {10/(1+9*rho):.1f} independent\nrecords, near half open', ha='left', size=11)
    words(ax, 2, 3, 'Filled: open. Empty: closed. The second row holds runs of equal values.', ha='left', color=SOFT)
    plain(fig, 'a02-idea')


if __name__ == '__main__':
    one_run()
    one_run(True)
    records()
    correlation()
    rain()
    rain(True)
    main_result()
    main_result(True)
    rule()
    variance()
    found()
    widths()
    widths(True)
    areas()
    values()
    values(True)
    batches()
    second_route()
    planner()
    a_idea()
