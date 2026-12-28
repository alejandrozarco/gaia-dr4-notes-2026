"""The two figures of the note on the eclipsing giants, from the data files.   usage: make_figures.py FOLDER   (writes eclipsing_giants_folded.png and eclipsing_giants_velocities.png)"""
import os, sys, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from common import table, stars, light, fold, trapezoid
from conjunction import fit, velocity, in_front

COL = {'DASCH_blue': ('#257de0', 'photographic blue (Harvard plates)'), 'ASASSN_g': ('#1f9d6b', 'ASAS-SN g'), 'ASASSN_V': ('#e0682a', 'ASAS-SN V')}
INK, GREY = '#191919', '#666666'
plt.rcParams.update({'font.size': 9, 'axes.edgecolor': '#bbbbbb', 'text.color': INK, 'axes.labelcolor': INK, 'xtick.color': GREY, 'ytick.color': GREY, 'axes.linewidth': .8})
def tidy(a):
    [a.spines[n].set_visible(False) for n in ('top', 'right')]; a.grid(axis='y', color='#eeeeee', lw=.8); a.set_axisbelow(True)
def binned(x, y, s, edges, least):      # medians, with errors from the scatter given in the table
    k = np.digitize(x, edges) - 1; o = [(x[k == i].mean(), np.median(y[k == i]), 1.25 * np.sqrt(np.mean(s[k == i] ** 2) / (k == i).sum())) for i in range(len(edges) - 1) if (k == i).sum() >= least]
    return np.array(o).reshape(-1, 3).T

R = table('05_results.csv').set_index('star'); depth = {'DASCH_blue': 'depth_blue_plates_mag', 'ASASSN_g': 'depth_asassn_g_mag', 'ASASSN_V': 'depth_asassn_v_mag'}
fig, A = plt.subplots(4, 3, figsize=(11, 11.6), gridspec_kw=dict(hspace=.42, wspace=.24)); A = A.ravel()
for a, s in zip(A, stars()):
    r = R.loc[s]; L = light('01_light_eclipses_masked.csv', s); W = r.length_half_depth_d; h = max(1.5 * W, 1.2 * W + r.ingress_d); u = np.linspace(-h, h, 600); lim = []
    for b, (c, l) in COL.items():
        if b not in L: continue
        t, m, e = L[b]; x = fold(t, r.period_d, r.mid_eclipse_bjd); g = np.abs(x) < h; X, Y, E = binned(x[g], m[g], e[g], np.linspace(-h, h, 14 if b == 'DASCH_blue' else 30), 3 if b == 'DASCH_blue' else 2)
        lim += [*Y, r[depth[b]]]; a.errorbar(X, Y, E, fmt='o', ms=4, color=c, mec='white', mew=.4, elinewidth=1, label=l); a.plot(u, r[depth[b]] * trapezoid(u, W, r.ingress_d), color=c, lw=1.3, alpha=.8)
    a.set_title('%s,  %s d' % (s, '%.0f' % r.period_d if r.period_d > 500 else '%.1f' % r.period_d) + ('  (open case)' if s.startswith('TYC 8698') else ''), loc='left', fontsize=9.5)
    m = .12 * np.ptp(lim); a.set_ylim(max(lim) + m, min(lim) - m); a.set_xlim(-h, h); tidy(a)
a = A[11]; d = table('06_tess_sector19_raw_tyc3732.csv'); r = R.loc['TYC 3732-223-1']; k = np.round((2458833 - r.mid_eclipse_bjd) / r.period_d); end = r.mid_eclipse_bjd + k * r.period_d + r.length_half_depth_d / 2
a.plot(d.bjd_tdb - 2458800, d.dmag, 'o', ms=3, color='#7b5cc4', mec='none', label='TESS, light as measured (2 h means)'); a.axvspan(end - 2458800 - .16, end - 2458800 + .16, color='#dddddd', lw=0); a.axvline(end - 2458800, color=GREY, lw=1, ls=(0, (4, 3)))
a.text(end - 2458800 - .7, -.028, 'expected end\nof the eclipse', color=GREY, fontsize=8.5, va='center', ha='right'); a.invert_yaxis(); a.set_title('TYC 3732-223-1, TESS sector 19', loc='left', fontsize=9.5); a.set_xlabel('BJD - 2458800, days'); tidy(a)
for i in (8, 9, 10): A[i].set_xlabel('days from mid-eclipse')
for i in (0, 3, 6, 9): A[i].set_ylabel('magnitudes fainter')
H = {}
for a in A: H.update({l: h for h, l in zip(*a.get_legend_handles_labels())})
fig.legend(H.values(), H.keys(), loc='upper center', ncol=4, frameon=False, bbox_to_anchor=(.5, .935)); fig.savefig(os.path.join(sys.argv[1], 'eclipsing_giants_folded.png'), dpi=150, bbox_inches='tight', facecolor='white'); plt.close(fig)

V = table('03_dr4_epoch_velocities.csv'); fig, A = plt.subplots(4, 3, figsize=(11, 10.6), gridspec_kw=dict(hspace=.42, wspace=.24)); A = A.ravel()
for a, s in zip(A, stars()):
    r = R.loc[s]; d = V[V.star == s]; t, v, e = d.bjd.values, d.rv_km_s.values, d.rv_error_km_s.values; tm = t.mean(); q = fit(t, v, np.hypot(e, .3), r.period_d, 0, tm); p = np.linspace(-.5, .5, 400)
    x = fold(t, r.period_d, r.mid_eclipse_bjd) / r.period_d; a.plot(p, velocity(q, r.mid_eclipse_bjd + p * r.period_d, r.period_d, tm) - q[0], color='#e0682a', lw=1.5, label='orbit fitted with the period of the eclipses')
    a.errorbar(x, v - q[0], e, fmt='o', ms=4, color='#257de0', mec='white', mew=.4, elinewidth=1, zorder=4, label='Gaia DR4 velocities'); w = max(r.length_half_depth_d / r.period_d / 2, .004); a.axvspan(-w, w, color='#dddddd', lw=0, label='eclipse'); a.axhline(0, color='#cccccc', lw=.8, zorder=0)
    a.set_title(s + ('  (open case)' if s.startswith('TYC 8698') else ''), loc='left', fontsize=9.5); a.set_xlim(-.5, .5); tidy(a)
A[11].axis('off'); A[11].legend(*A[0].get_legend_handles_labels(), loc='center', frameon=False)
for i in (8, 9, 10): A[i].set_xlabel('cycles from mid-eclipse')
for i in (0, 3, 6, 9): A[i].set_ylabel('velocity, km/s')
fig.savefig(os.path.join(sys.argv[1], 'eclipsing_giants_velocities.png'), dpi=150, bbox_inches='tight', facecolor='white')
