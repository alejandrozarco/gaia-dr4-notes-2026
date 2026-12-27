"""The three figures of the note, from the data files and the three-body model.

python figures.py ../../data/3355773092148236288 ../../figures
Blue: tilt about 29 deg; orange: about 150 deg. Needs numpy, matplotlib and a C compiler (for three_body.c)."""
import csv, os, sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import three_body as B

DATA, OUT = sys.argv[1], sys.argv[2]
STEM = os.path.join(OUT, '3355773092148236288_')
FITS = B.load(os.path.join(DATA, 'model_best_fits.json'))
WAYS = ('tilt29', 'tilt150')
INK, GREY, GRID = '#191919', '#5c5c5c', '#dedede'
COLOUR = {'tilt29': '#2a78d6', 'tilt150': '#eb6834'}
DASH = (0, (5, 2))
LINE = {'tilt29': '-', 'tilt150': DASH}
LABEL = {'tilt29': 'model, tilt about 29°', 'tilt150': 'model, tilt about 150°'}
plt.rcParams.update({'font.size': 10.5, 'axes.edgecolor': '#9a9a9a', 'axes.labelcolor': INK, 'xtick.color': GREY, 'ytick.color': GREY, 'text.color': INK,
                     'axes.spines.top': False, 'axes.spines.right': False, 'font.family': 'DejaVu Sans', 'figure.facecolor': 'white',
                     'savefig.facecolor': 'white', 'axes.titlesize': 11, 'axes.titlelocation': 'left'})


def table(name):
    with open(os.path.join(DATA, name), encoding='utf-8') as f:
        return list(csv.DictReader(l for l in f if l[0] != '#'))


def finish(fig, axes, name, dpi):
    for a in axes:
        a.grid(axis='y', color=GRID, lw=.6)
        a.set_axisbelow(True)
    fig.savefig(STEM + name + '.png', dpi=dpi, bbox_inches='tight')
    plt.close(fig)


def depth_vs_year():
    curve, depths = table('model_depth_vs_year.csv'), table('depths.csv')
    y = np.array([float(r['year']) for r in curve])
    fig, (a, b) = plt.subplots(1, 2, figsize=(12.6, 5.3), gridspec_kw=dict(width_ratios=[1.5, 1], wspace=.2))
    for w in WAYS:
        best, low, high = [np.array([float(r['TESS_%s_%s' % (w, k)]) for r in curve]) for k in ('best', 'lowest', 'highest')]
        a.fill_between(y, low, high, color=COLOUR[w], alpha=.16, lw=0)
        a.plot(y, best, color=COLOUR[w], ls=LINE[w], lw=2, label=LABEL[w])
        # the TESS years straight from the model: one point for each eclipse, running mean over the two kinds, outer eclipses left out
        c = B.conjunctions(FITS[w], 1300., 4700.)
        d = 100 * B.losses(FITS[w], B.seen(FITS[w], c[:, 0]), 'TESS')
        d[B.near_outer(FITS[w], c[:, 0])] = np.nan
        b.plot(B.year(c[1:-1, 0]), np.maximum(np.convolve(d, [.25, .5, .25], 'same')[1:-1], 1e-6), color=COLOUR[w], ls=LINE[w], lw=2)
    style = {'Hipparcos': ('s', 'Hipparcos'), 'ASAS-3': ('^', 'ASAS'), 'STEREO HI-1A': ('P', 'STEREO HI-1A (Wraight et al. 2011)'), 'KELT': ('v', 'KELT'), 'MASCARA': ('D', 'MASCARA')}
    named, tess = set(), {}
    for r in depths:
        x, d, e = float(r['year']), float(r['depth_percent']), float(r['error'] or 0)
        if r['data'] in style:
            m, n = style[r['data']]
            f = float(r['to_TESS'])
            a.errorbar(x, d * f, yerr=e * f or None, fmt=m, ms=8, color=INK, mec='white', mew=.8, elinewidth=1.2, label=None if n in named else n, zorder=5)
            named.add(n)
        else:
            tess.setdefault(x, []).append(d)
            full = r['kind'] == 'A'
            b.errorbar(x + (-1 if full else 1) * (.07 if x < 2026 else .006), d, yerr=e, fmt='o', ms=8, color=INK, mfc=INK if full else 'white', mec='white' if full else INK,
                       mew=.9 if full else 1.4, elinewidth=1.2, zorder=6, label=None if r['kind'] in named else 'eclipse ' + r['kind'])
            named.add(r['kind'])
    a.plot(list(tess), [np.mean(v) for v in tess.values()], 'o', ms=8, color=INK, mec='white', mew=.8, label='TESS', zorder=6)
    a.set(xlim=(1974, 2030), ylim=(0, 27), yticks=range(0, 21, 4), xlabel='year', ylabel='depth of the eclipses of the pair (%), TESS band', title='(a) all light, 1991 to 2026')
    a.legend(frameon=False, fontsize=9, loc='upper left', ncol=2, columnspacing=1.6)
    b.set_yscale('log')
    b.set(ylim=(.004, 9), xlim=(2018.2, 2027.9), xticks=range(2019, 2028, 2), xlabel='year', ylabel='depth (%)', title='(b) the TESS years, logarithmic scale')
    b.set_yticks([.01, .1, 1], ['0.01', '0.1', '1'])
    b.legend(frameon=False, fontsize=9, loc='lower left')
    finish(fig, (a, b), 'depth_vs_year', 130)


def folded_light():
    rows = table('folded_light.csv')
    panels = list(dict.fromkeys(r['panel'] for r in rows))
    fig, axes = plt.subplots(2, 5, figsize=(15, 6.8), sharex=True, sharey='row', gridspec_kw=dict(wspace=.07, hspace=.3))
    g = np.linspace(-6, 6, 241)
    for a, name in zip(axes.ravel(), panels):
        q = [r for r in rows if r['panel'] == name]
        tess, middle = q[0]['band'] == 'TESS', float(q[0]['panel_BTJD'])
        for r in q:
            full, kelt = r['kind'] == 'A', r['data'] == 'KELT'
            a.plot(float(r['hours']), 100 * float(r['light']), 'v' if kelt else 'o', ms=3.4 if kelt else 4.6 if tess else 5, mec=GREY if kelt else INK,
                   mfc=(GREY if kelt else INK) if full else 'white', mew=.7 if kelt else .9, zorder=3 if kelt else 4)
        for w in WAYS:
            c = B.conjunctions(FITS[w], middle - 60, middle + 60)[:, 0]
            c = c[~B.near_outer(FITS[w], c)]
            for k in ('A', 'B') if w == 'tilt29' else ('A',):
                z = min((t for t in c if B.kind(t) == k), key=lambda t: abs(t - middle))
                a.plot(g, 100 * B.light(FITS[w], z + g / 24, q[0]['band']), color=COLOUR[w], ls=DASH if w == 'tilt150' else '-' if k == 'A' else (0, (1, 1.4)), lw=1.8, zorder=5 if tess else 2)
        a.set_title(name.replace(' and ', ' and\n'), fontsize=10)
        a.set(xlim=(-6, 6), xticks=[-4, 0, 4])
    axes[0, 0].set(ylim=(76, 106), ylabel='light (%)')
    axes[1, 0].set(ylim=(96.2, 100.35), ylabel='light (%), finer scale')
    for a in axes[1]:
        a.set_xlabel('hours from mid eclipse')
    dot = lambda m, c, f, n: Line2D([], [], marker=m, ls='', color=c, mfc=f, ms=5.5, label=n)
    bar = lambda c, s, n: Line2D([], [], color=c, lw=2, ls=s, label=n)
    fig.legend(handles=[dot('o', INK, INK, 'eclipse A'), dot('o', INK, 'white', 'eclipse B'), dot('v', GREY, GREY, 'KELT'), bar(COLOUR['tilt29'], '-', 'tilt about 29°, A'),
                        bar(COLOUR['tilt29'], (0, (1, 1.4)), 'tilt about 29°, B'), bar(COLOUR['tilt150'], DASH, 'tilt about 150°, A')],
               loc='upper center', ncol=6, frameon=False, fontsize=10, bbox_to_anchor=(.5, 1.))
    finish(fig, axes.ravel(), 'folded_light', 120)


def outer_eclipses():
    rows = table('outer_eclipse_light.csv')
    get = lambda e, d: np.array([[float(r['BTJD']), 100 * float(r['light'])] for r in rows if r['event'] == e and r['data'] == d]).T
    start = lambda y, m: (B.datetime.datetime(y, m, 1) - B.datetime.datetime(2000, 1, 1, 12)).total_seconds() / 86400 + 2451545 - 2457000 - 1
    fig, (a, b, c) = plt.subplots(1, 3, figsize=(15.5, 4.9), gridspec_kw=dict(wspace=.17, width_ratios=[1, 1, 1.05]))

    def model(ax, z, t, band, end=''):
        for w in WAYS:
            ax.plot(t - z, 100 * B.light(FITS[w + end], t, band), color=COLOUR[w], ls=LINE[w], lw=2, label=LABEL[w] if ax is a else None)

    z = start(2015, 3)
    model(a, z, np.arange(86., 99.4, .01), 'MASCARA', '_forecast')
    x, y = get('2015-03', 'MASCARA')
    a.plot(x - z, y, 'o', ms=5, color=INK, mec='white', mew=.5, label='MASCARA, hourly', zorder=5)
    x, y = get('2015-03', 'KELT')
    a.plot(x - z, y, 'v', ms=6.5, mfc='white', mec=INK, mew=1.1, label='KELT', zorder=5)
    a.set(xlim=(4.5, 17.9), xticks=range(6, 17, 2), ylim=(58, 106.5), xlabel='March 2015 (UTC)', ylabel='light (%)')
    a.set_title('(a) March 2015: models made without these data', fontsize=10.5)
    a.legend(frameon=False, fontsize=9, loc='lower right')

    z = start(2021, 10)
    model(b, z, np.arange(2508.6, 2515.6, .01), 'TESS')
    x, y = get('2021-10', 'TESS')
    b.plot(x - z, y, 'o', ms=2.8, color=INK, label='TESS, good data', zorder=4)
    x, y = get('2021-10', 'TESS flagged')
    b.plot(x - z, y, 'o', ms=4, mfc='white', mec=GREY, mew=.9, label='TESS, flagged data', zorder=5)
    b.set(xlim=(20.8, 28.2), xticks=range(21, 29), ylim=(88, 101.2), xlabel='October 2021 (UTC)')
    b.set_title('(b) October 2021, TESS', fontsize=10.5)
    b.legend(frameon=False, fontsize=9, loc='lower left')

    z = start(2028, 5)
    model(c, z, np.arange(z + 4, z + 19, .01), 'V')
    c.set(xlim=(4, 18), xticks=range(4, 19, 2), ylim=(78, 101.5), xlabel='May 2028 (UTC)')
    c.set_title('(c) May 2028, expected in V, giant in front', fontsize=10.5)
    c.text(4.3, 79., 'The date may be off by several days:\nfits without the older surveys give\n19 April to 14 May.', fontsize=9, color=GREY, va='bottom')
    finish(fig, (a, b, c), 'outer_eclipses', 125)


if __name__ == '__main__':
    depth_vs_year()
    folded_light()
    outer_eclipses()
