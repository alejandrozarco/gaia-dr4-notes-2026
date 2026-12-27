"""Figure of note 14: eclipse delay against the phase of the 671.7 d orbit, and the folded TESS light with the delay taken out.
usage: figure.py OUT.png     (input: data files 03, 04, 05)"""
import os, sys, json, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
import orbit
D = os.path.join(orbit.DATA, '%s'); R = json.load(open(D % '05_delay_fit.json')); d = np.genfromtxt(D % '03_time_shifts.tsv', names=True); f = np.genfromtxt(D % '04_folded_light.tsv', names=True)
B, O, I, G = '#257de0', '#f47230', '#191919', '#666666'
plt.rcParams.update({'font.size': 10, 'axes.edgecolor': '#bbbbbb', 'text.color': I, 'axes.labelcolor': I, 'xtick.color': G, 'ytick.color': G, 'font.family': 'sans-serif', 'font.sans-serif': ['Helvetica', 'Arial', 'DejaVu Sans']})
fig, (a, b) = plt.subplots(1, 2, figsize=(11.5, 4.6), gridspec_kw=dict(width_ratios=[1.25, 1], wspace=.22)); q, x = R['q'], R['x']
o = orbit.DPAC; phase = lambda t: ((t - orbit.T0G - o['Tp']) / o['P']) % 1; p = np.linspace(0, 1, 400); t = orbit.T0G + o['Tp'] + p * o['P']; z = orbit.z(t)
a.axhline(0, color='#bbbbbb', lw=1); a.plot(p, orbit.z(t) / 60, color=G, lw=1.6, ls=(0, (5, 3)), label='if the dips came from the giant'); a.plot(p, -q * z / 60, color=O, lw=2.2, label='shape of the Gaia orbit, fitted size (giant / pair = %.2f)' % q)
y = (d['shift_s'] - x[0] - x[1] * (d['BTJD_mean'] - 2400) / 1000) / 60; e = d['error_s'] / 60; s = d['sector'] < 55
for g, fc, l in ((s, 'white', 'TESS, QLP light (sectors 24, 25, 52)'), (~s, B, 'TESS, TESS-SPOC light (58, 59, 78, 85, 86)')):
    a.errorbar(phase(d['BTJD_mean'][g]), y[g], e[g], fmt='o', ms=7, color=B, mfc=fc, mec=B if fc == 'white' else 'white', mew=1.4 if fc == 'white' else .8, elinewidth=1.4, zorder=5, label=l)
for n in np.unique(d['sector']):
    g = d['sector'] == n; X, Y = phase(d['BTJD_mean'][g]).mean(), y[g].mean(); dx, dy, ha = {24: (-.03, -1.1, 'right'), 25: (.035, .5, 'left'), 52: (.03, .7, 'left'), 58: (0, 1.4, 'center'), 59: (.03, -1.1, 'left'), 78: (-.02, -1.8, 'center'), 85: (.04, -.5, 'left'), 86: (.04, -.4, 'left')}[int(n)]
    a.text(X + dx, Y + dy, '%d' % n, color=G, fontsize=9, ha=ha, va='center')
a.set(xlim=(0, 1), ylim=(-12.5, 23), xlabel='phase of the 671.7 d orbit (0 = periastron)', ylabel='dips late (+) or early (-), minutes'); a.legend(frameon=False, fontsize=9, loc='upper left', labelcolor=I)
a.set_title('Time shifts per half sector (constant and period term taken out)', loc='left', fontsize=11)
pm = f['phase_mean']; pp = np.r_[pm - 1, pm, pm + 1]; m = np.tile(f['mmag_mean'], 3); g = (pp > -.25) & (pp < .75); h = np.arange(1, 11); u = np.linspace(-.25, .75, 600); c = np.array(R['coef']); M = -1085.7 * np.log1p(np.c_[np.cos(2 * np.pi * np.outer(u, h)), np.sin(2 * np.pi * np.outer(u, h))] @ c)
b.plot(u, M, color=O, lw=2.2, label='common light shape (10 harmonics)'); b.plot(pp[g], m[g], 'o', color=B, ms=5.5, mec='white', mew=.6, label='TESS, mean of 80 phase bins', zorder=4); b.set(xlim=(-.25, .75), xlabel='phase of the .82855 d pair, delay taken out', ylabel='brightness change, mmag (fainter is down)'); b.set_ylim(14.5, -10.5); b.legend(frameon=False, fontsize=9, loc='upper left', labelcolor=I, ncol=1); b.set_title('Folded light: two unequal dips on a double wave', loc='left', fontsize=11)
b.text(0, 12.9, '%.1f mmag' % R['dip_mmag'][0], ha='center', color=G, fontsize=9); b.text(.5, 12.9, '%.1f mmag' % R['dip_mmag'][1], ha='center', color=G, fontsize=9)
for k in (a, b): [k.spines[n].set_visible(False) for n in ('top', 'right')]; k.grid(axis='y', color='#eeeeee', lw=.8); k.set_axisbelow(True)
fig.savefig(sys.argv[1], dpi=170, bbox_inches='tight', facecolor='white')
