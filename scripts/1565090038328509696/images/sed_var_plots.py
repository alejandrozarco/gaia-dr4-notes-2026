"""Variability per band, colours vs Best et al. 2018 field L0-L3 (PS1, 2MASS, AllWISE), SED plot, position-vs-time plot."""
import sys, os, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from astropy.table import Table
import meas as M
W = M.W; O = os.path.join(W, 'out')
D = pd.read_csv(os.path.join(O, 'epochs.csv'))
D['type'] = D['type'].fillna('')
lines = []
# ---- photometric sets: detected single epochs (WISE: method A only, halo-limited)
det = D[(D.detected | (D.survey == 'WISE') & (D.snA >= 5)) & (D['type'] != 'stack')].copy()
det['key'] = det.survey + ' ' + det.band
var = []
for k, g in det.groupby('key'):
    m, e = g.mag.values, g.emag_tot.values
    w = 1 / e ** 2; mu = np.sum(w * m) / w.sum(); emu = 1 / np.sqrt(w.sum())
    chi2 = float(np.sum(((m - mu) / e) ** 2)); n = len(m)
    mx = 0.0
    for i in range(n):
        for j in range(i + 1, n): mx = max(mx, abs(m[i] - m[j]) / np.hypot(e[i], e[j]))
    var.append(dict(band=k, n=n, years=f'{g.year.min():.2f}-{g.year.max():.2f}', wmean=mu, e_wmean=emu, sd=np.std(m, ddof=1) if n > 1 else np.nan,
                    range=m.max() - m.min(), chi2=chi2, dof=n - 1, max_pair_sigma=mx, verdict=('possible variability' if mx > 5 else 'no variability detected')))
V = pd.DataFrame(var); V.to_csv(os.path.join(O, 'variability.csv'), index=False)
lines.append('VARIABILITY (detected single epochs; errors = formal + halo mirror scatter + zero point)')
lines.append(V.round(3).to_string(index=False))
# cross-survey same-band comparisons (different systems; indicative only)
def wm(key):
    r = V[V.band == key]; return (float(r.wmean.iloc[0]), float(r.e_wmean.iloc[0])) if len(r) else (np.nan, np.nan)
J2, H2, K2 = wm('2MASS J'), wm('2MASS H'), wm('2MASS Ks'); JU, HU, KU = wm('UHS J'), wm('UHS H'), wm('UHS K')
lines.append(f'2MASS (1999-2000) vs UHS calibrated to 2MASS PSC stars (2015-2023): dJ {J2[0]-JU[0]:+.3f}+-{np.hypot(J2[1],JU[1]):.3f}, '
             f'dH {H2[0]-HU[0]:+.3f}+-{np.hypot(H2[1],HU[1]):.3f}, dK {K2[0]-KU[0]:+.3f}+-{np.hypot(K2[1],KU[1]):.3f} '
             '(UHS is MKO; L-dwarf colour terms 2MASS-MKO ~ +0.08 J, ~0 H, +0.03 K, Dupuy & Liu 2012)')
# ---- colours vs Best et al. 2018 (field L0-L3, PS1 + 2MASS + AllWISE)
B = Table.read(os.path.join(W, 'data/best2018_L0L3_north_sel_copy.ecsv')).to_pandas()
def colname(c):
    for k in B.columns:
        if k.lower() == c.lower(): return k
    return None
cJ, cH, cK = colname('Jmag'), colname('Hmag'), colname('Ksmag')
cW1, cW2 = colname('W1mag'), colname('W2mag')
B['sp'] = B['SpT'].astype(str).str.extract(r'L(\d(?:\.\d)?)')[0].astype(float)
B = B[B.sp.notna()]
tgt = dict(i=wm('PS1 i'), z=wm('PS1 z'), y=wm('PS1 y'), J=JU, H=HU, K=KU,   # UHS images calibrated on 2MASS PSC stars (S/N 80-120; 2MASS J is S/N 5-8)
 W1=wm('WISE W1'), W2=wm('WISE W2'))
cols = [('i', 'z', 'PS1imag', 'PS1zmag'), ('z', 'y', 'PS1zmag', 'PS1ymag'), ('y', 'J', 'PS1ymag', cJ), ('J', 'K', cJ, cK), ('H', 'K', cH, cK), ('K', 'W1', cK, cW1), ('W1', 'W2', cW1, cW2)]
lines.append('\nCOLOURS vs Best et al. 2018 field L0-L3 (not young, not binary; table copied to data/)')
crow = []
for a, b, ca, cb in cols:
    if ca is None or cb is None: continue
    tc = tgt[a][0] - tgt[b][0]; te = np.hypot(tgt[a][1], tgt[b][1])
    if a in ('i', 'z', 'y') or b in ('z', 'y'): te = np.hypot(te, 0.05)   # optical halo systematic floor (PS1 differs from SDSS z/LS z)
    if a.startswith('W') or b.startswith('W'): te = np.hypot(te, 0.15)   # WISE halo-limited (methods A and B disagree)
    ref = {}
    for s in [0, 1, 2, 3]:
        x = (B[ca] - B[cb])[(np.floor(B.sp) == s)].dropna(); x = x[(x > -5) & (x < 8)]
        ref[f'L{s}'] = (x.median(), 1.4826 * np.median(np.abs(x - x.median())), len(x)) if len(x) else (np.nan, np.nan, 0)
    near = min(ref, key=lambda k: abs(ref[k][0] - tc) if np.isfinite(ref[k][0]) else 99)
    lo = min(v[0] - 2 * max(v[1], 0.05) for v in ref.values() if np.isfinite(v[0])); hi = max(v[0] + 2 * max(v[1], 0.05) for v in ref.values() if np.isfinite(v[0]))
    usable = te < 0.15
    verdict = ('halo-limited, no verdict' if not usable else ('consistent with field early-L' if lo <= tc <= hi else
               ('redder than field L0-L3 locus' if tc > hi else 'bluer than field L0-L3 locus')))
    crow.append(dict(colour=f'{a}-{b}', target=tc, err=te, **{k: f'{v[0]:.2f}+-{v[1]:.2f} (n{v[2]})' for k, v in ref.items()}, nearest=near, verdict=verdict))
CR = pd.DataFrame(crow); CR.to_csv(os.path.join(O, 'colours.csv'), index=False)
lines.append(CR.round(3).to_string(index=False))
lines.append('Young / low-gravity early-L (from memory, Faherty et al. 2016; Liu et al. 2016): J-K redder than field by ~0.2-0.5 mag, '
             'W1-W2 redder by ~0.1-0.2 mag. [from memory]')
open(os.path.join(O, 'photometry_summary.txt'), 'w').write('\n'.join(lines) + '\n')
print('\n'.join(lines))

# ---- SED plot (Vega/AB as catalogued per survey; positions at effective wavelengths)
lam = {'SDSS i': 0.75, 'SDSS z': 0.89, 'PS1 i': 0.75, 'PS1 z': 0.87, 'PS1 y': 0.96, '2MASS J': 1.24, '2MASS H': 1.65, '2MASS Ks': 2.16,
       'UHS J': 1.25, 'UHS H': 1.63, 'UHS K': 2.20, 'WISE W1': 3.35, 'WISE W2': 4.60}
fig, ax = plt.subplots(1, 2, figsize=(12, 4.6))
for _, r in V.iterrows():
    if r.band not in lam: continue
    c = 'tab:gray' if r.band.startswith('WISE') else ('tab:blue' if r.band.startswith(('SDSS', 'PS1')) else 'tab:red')
    ax[0].errorbar(lam[r.band] * (1.01 if r.band.startswith('UHS') else 1), r.wmean, yerr=max(r.e_wmean, 0.02), fmt='o', color=c, ms=5)
    ax[0].annotate(r.band, (lam[r.band], r.wmean), fontsize=7, xytext=(4, 4), textcoords='offset points')
ax[0].invert_yaxis(); ax[0].set_xscale('log'); ax[0].set_xlabel('wavelength (micron)'); ax[0].set_ylabel('mag (survey system; WISE halo-limited, grey)')
ax[0].set_title('Gaia DR4 1565090038328509696: mean magnitudes, 1999-2023', fontsize=9)
# colour-colour J-K vs y-J and K-W1
x = (B['PS1ymag'] - B[cJ]); y = (B[cJ] - B[cK])
sc = ax[1].scatter(x, y, c=B.sp, cmap='viridis', s=14, vmin=0, vmax=3, label='Best+2018 field L0-L3')
plt.colorbar(sc, ax=ax[1], label='L subtype')
tx = tgt['y'][0] - tgt['J'][0]; ty = tgt['J'][0] - tgt['K'][0]
ax[1].errorbar(tx, ty, xerr=np.hypot(np.hypot(tgt['y'][1], tgt['J'][1]), 0.05), yerr=np.hypot(tgt['J'][1], tgt['K'][1]), fmt='*', color='tab:red', ms=14, label='target (PS1 y; UHS J/K on 2MASS scale)')
ax[1].set_xlabel('y(PS1) - J (2MASS scale)'); ax[1].set_ylabel('J - Ks (2MASS)'); ax[1].legend(fontsize=7); ax[1].set_xlim(0.5, 3.5); ax[1].set_ylim(0.6, 2.4)
fig.tight_layout(); fig.savefig(os.path.join(W, 'figs/sed_colours.png'), dpi=110); plt.close(fig)

# ---- position vs time (offsets from the Gaia DR4 2017.5 position, arcsec)
N = pd.read_csv(os.path.join(O, 'epochs_night.csv')); F = pd.read_csv(os.path.join(O, 'pm_fits.csv'))
mj = np.linspace(51000, 60500, 1500); yr = M.mjd2yr(mj)
fa, fd = M.plx_factors(M.TGT['ra'], M.TGT['dec'], mj)
fig, ax = plt.subplots(2, 1, figsize=(10, 7.5), sharex=True)
for k, (comp, f_, pm, ecol) in enumerate([('xi', fa, 'pmra', 'e_xi'), ('eta', fd, 'pmdec', 'e_eta')]):
    a = ax[k]; t = yr - 2017.5
    a.plot(yr, (M.TGT[pm] * t + M.TGT['plx'] * f_) / 1000, color='k', lw=1, label='Gaia DR4 track of the source (pm + parallax)')
    a.plot(yr, (M.ALC[pm] * t + M.TGT['plx'] * f_) / 1000, color='tab:orange', lw=1, ls='--', label="Alcor's DR4 motion from the same 2017.5 point")
    a.plot(yr, (M.TGT['plx'] * f_) / 1000, color='tab:blue', lw=0.8, ls=':', label='no proper motion (parallax only)')
    for sv, c in [('2MASS', 'tab:purple'), ('SDSS', 'tab:green'), ('PS1', 'tab:blue'), ('UHS', 'tab:red')]:
        g = N[N.survey == sv]; a.errorbar(g.year, g[comp] / 1000, yerr=g[ecol] / 1000, fmt='o', color=c, ms=4, label=sv if k == 0 else None)
    a.set_ylabel(('RA* offset' if comp == 'xi' else 'Dec offset') + ' (arcsec)')
ax[0].legend(fontsize=7, loc='upper left'); ax[1].set_xlabel('year')
p = F.iloc[[i for i, d in enumerate(F.dataset) if d.startswith('this lane images') and 'Gaia' not in d and F.plx_mode.iloc[i].startswith('fixed')][0]]
fig.suptitle(f"Positions from images only (no Gaia data of the source), 1999-2023, relative to its Gaia DR4 2017.5 position\n"
             f"fit: pm = ({p.pmra:.1f} +- {p.e_pmra:.1f}, {p.pmdec:.1f} +- {p.e_pmdec:.1f}) mas/yr; Gaia DR4 (114.55, -11.61); Alcor DR4 (112.61, -31.19)", fontsize=9)
fig.tight_layout(rect=[0, 0, 1, 0.94]); fig.savefig(os.path.join(W, 'figs/position_vs_time.png'), dpi=110); plt.close(fig)
# zoomed residual plot vs Gaia track and vs Alcor track
fig, ax = plt.subplots(2, 1, figsize=(10, 6), sharex=True)
for k, (comp, ff, pm, ecol) in enumerate([('xi', 'fa', 'pmra', 'e_xi'), ('eta', 'fd', 'pmdec', 'e_eta')]):
    a = ax[k]; t = N.year - 2017.5; gtr = M.TGT[pm] * t + M.TGT['plx'] * N[ff]
    tt = yr - 2017.5
    a.axhline(0, color='k', lw=1, label='Gaia DR4 track of the source')
    a.plot(yr, (M.ALC[pm] - M.TGT[pm]) * tt, color='tab:orange', ls='--', lw=1, label="Alcor's DR4 motion (same 2017.5 point)")
    for sv, c in [('2MASS', 'tab:purple'), ('SDSS', 'tab:green'), ('PS1', 'tab:blue'), ('UHS', 'tab:red')]:
        g = N[N.survey == sv]; gg = gtr[N.survey == sv]
        a.errorbar(g.year, g[comp] - gg, yerr=g[ecol], fmt='o', color=c, ms=4, label=sv if k == 0 else None)
    a.set_ylim(-700, 700); a.set_ylabel(('RA*' if comp == 'xi' else 'Dec') + ' minus Gaia track (mas)')
ax[0].legend(fontsize=7, ncol=3); ax[1].set_xlabel('year')
fig.suptitle('Residuals from the Gaia DR4 track; dashed: where the source would be if it moved exactly with Alcor (DR4 motion)', fontsize=9)
fig.tight_layout(rect=[0, 0, 1, 0.95]); fig.savefig(os.path.join(W, 'figs/position_residuals_vs_alcor.png'), dpi=110); plt.close(fig)
print('figs done')
