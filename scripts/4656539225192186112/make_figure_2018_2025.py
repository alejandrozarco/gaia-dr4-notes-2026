"""make_figure_2018_2025.py: figure 2 of note 8 (TOI-124, Gaia DR4 4656539225192186112; update of 2026-12-08).

Reads data/4656539225192186112/{05_tess_per_sector_fits.json, 06_tess_per_sector_depths.csv, 09_tess_qlp_per_sector_2020_2021.csv}
and writes figures/4656539225192186112_eclipses_2018_2025.png. Run from the repository root.
Top: eclipse duration T14 per sector; bottom: eclipse depth per sector. 2-min SPOC PDC values (05, 06; black) and QLP 600-s
values of 2020-2021 (09, errors as given there; green), with the weighted linear trends of the 2-min data alone (as in data file 08,
t0 = 2022.0)."""
import json, os
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SID = '4656539225192186112'
DD = os.path.join(ROOT, 'data', SID)
S = pd.DataFrame(json.load(open(os.path.join(DD, '05_tess_per_sector_fits.json')))['pdc']['sectors']); S['T14_e'] = (S.T14_hi - S.T14_lo) / 2
Dp = pd.read_csv(os.path.join(DD, '06_tess_per_sector_depths.csv')); Dp = Dp[Dp.flux == 'pdc'][['sector', 'dep', 'dep_e']]
M = S.merge(Dp, on='sector')
N = pd.read_csv(os.path.join(DD, '09_tess_qlp_per_sector_2020_2021.csv'))

def wline(x, y, e):
    W = 1 / e**2; A = np.vstack([np.ones_like(x), x - 2022.0]).T
    return np.linalg.solve(A.T @ (A * W[:, None]), A.T @ (W * y))
ct = wline(M.year.values, M.T14.values, M.T14_e.values)
cd = wline(M.year.values, M.dep.values * 1e3, M.dep_e.values * 1e3)
print('2-min trends: T14 %.2f %+.3f (t - 2022) min; depth %.3f %+.4f (t - 2022) ppt' % (ct[0], ct[1], cd[0], cd[1]))

fig, ax = plt.subplots(2, 1, figsize=(7.4, 7.2), sharex=True)
yl = np.linspace(2018.3, 2026.2, 10)
ax[0].errorbar(M.year, M.T14, M.T14_e, fmt='o', ms=4, color='#333333', ecolor='#999999', lw=1, label='TESS SPOC 2-min (note 8)')
ax[0].errorbar(N.year, N.T14_min, N.T14_err_min, fmt='D', ms=4, color='#2a8a4a', ecolor='#90c8a0', lw=1, label='TESS QLP 600-s FFI, sectors 27-39')
ax[0].plot(yl, ct[0] + ct[1] * (yl - 2022.0), '-', color='#777777', lw=1, label='linear trend (note 8)')
ax[0].set_ylabel('eclipse duration T14 (min)'); ax[0].legend(fontsize=7, frameon=False, loc='lower left')
ax[1].errorbar(M.year, M.dep * 1e3, M.dep_e * 1e3, fmt='o', ms=4, color='#333333', ecolor='#999999', lw=1)
ax[1].errorbar(N.year, N.depth_ppt, N.depth_err_ppt, fmt='D', ms=4, color='#2a8a4a', ecolor='#90c8a0', lw=1)
ax[1].plot(yl, cd[0] + cd[1] * (yl - 2022.0), '-', color='#777777', lw=1)
ax[1].set_ylabel('eclipse depth (ppt; central-half box)'); ax[1].set_xlabel('year')
for a in ax: a.grid(alpha=0.25, lw=0.5)
fig.suptitle('TOI-124: eclipse duration and depth per TESS sector, 2018-2025', fontsize=10)
fig.text(0.01, 0.005, 'TIC 29831208. TESS SPOC 2-min PDC (MAST) and QLP 600-s SAP light curves (MAST HLSP); fixed eclipse shape, impact parameter free per sector.', fontsize=6, color='#555555')
fig.tight_layout(rect=(0, 0.015, 1, 1))
out = os.path.join(ROOT, 'figures', f'{SID}_eclipses_2018_2025.png')
fig.savefig(out, dpi=150); print('wrote', os.path.relpath(out, ROOT))
