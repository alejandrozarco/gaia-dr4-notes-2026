"""make_figure.py: figure for note 8 (TOI-124, Gaia DR4 4656539225192186112) from the data files of this note.

Reads data/4656539225192186112/{01_gaia_dr4_nss_two_body_orbit.csv, 02_gaia_dr4_nss_masses.csv, 05_tess_per_sector_fits.json,
06_tess_per_sector_depths.csv} and writes figures/4656539225192186112_eclipses.png.

Panel a: TESS per-sector eclipse mid-time offsets (linear term removed) against the light-travel-time curve of the bright star
from the DR4 SB1 solution, scaled by s = +1 (eclipses on the bright star) and s = -m1/m2 (eclipses in the companion pair).
The fit is the same as in 07_light_travel_time_fit.csv: off = c0 + c1 (t - t_mean) + s dt_A(t), errors floored at 0.3 min,
sectors at the edge of the impact-parameter grid dropped, s error scaled by sqrt(chi2/dof) if > 1.
Panel b: eclipse duration T14 per sector with a weighted linear fit. Panel c: eclipse depth per sector (box depth, PDC).
"""
import json, os, sys
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SID = '4656539225192186112'
DD = os.path.join(ROOT, 'data', SID)
REF = 2457936.875                    # J2017.5 (TCB), reference of DR4 t_periastron
C_AU_MIN = 499.004784 / 60           # light time for 1 au, minutes

orb = pd.read_csv(os.path.join(DD, '01_gaia_dr4_nss_two_body_orbit.csv'), dtype={'source_id': str})
mas = pd.read_csv(os.path.join(DD, '02_gaia_dr4_nss_masses.csv'), dtype={'source_id': str})
meas = json.load(open(os.path.join(DD, '05_tess_per_sector_fits.json')))
dep = pd.read_csv(os.path.join(DD, '06_tess_per_sector_depths.csv'))
m1, m2 = float(mas.m1.iloc[0]), float(mas.m2.iloc[0])
sb = orb[orb.solution_type == 'SB1'].iloc[0]
P, e, w, K = sb.period, sb.eccentricity, np.radians(sb.arg_periastron), sb.semi_amplitude_primary
Tp = REF + sb.t_periastron
a1sini = K * 86400 * P * np.sqrt(1 - e**2) / (2 * np.pi) / 1.495978707e8   # au

def kepler(M, e):
    E = M.copy()
    for _ in range(60):
        E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    return E

def dtA(jd):
    M = 2 * np.pi * (((jd - Tp) / P) % 1)
    E = kepler(M, e)
    nu = 2 * np.arctan2(np.sqrt(1 + e) * np.sin(E / 2), np.sqrt(1 - e) * np.cos(E / 2))
    return a1sini * C_AU_MIN * ((1 - e**2) / (1 + e * np.cos(nu)) * np.sin(nu + w) + e * np.sin(w))

S = [r for r in meas['pdc']['sectors'] if r.get('tc_offset_err_min') and np.isfinite(r['tc_offset_err_min']) and not r.get('edge_b')]
yr = np.array([r['year'] for r in S]); jd = 2451545.0 + (yr - 2000) * 365.25
off = np.array([r['tc_offset_min'] for r in S]); eoff = np.array([max(r['tc_offset_err_min'], 0.3) for r in S])
wt = 1 / eoff**2; tm = jd.mean()

def wls(X, y, wt):
    A = X * np.sqrt(wt)[:, None]
    c, *_ = np.linalg.lstsq(A, y * np.sqrt(wt), rcond=None)
    chi = float(np.sum(wt * (y - X @ c)**2))
    return c, np.sqrt(np.diag(np.linalg.inv(A.T @ A))), chi

X0 = np.vstack([np.ones_like(jd), (jd - tm) / 365.25]).T
X1 = np.column_stack([X0, dtA(jd)])
c0, _, chi0 = wls(X0, off, wt)
c1, ce1, chi1 = wls(X1, off, wt)
infl = np.sqrt(max(1, chi1 / (len(off) - 3)))
s, se = c1[2], ce1[2] * infl
print(f'sectors {len(off)}; chi2 {chi0:.1f}/{len(off)-2} without, {chi1:.1f}/{len(off)-3} with the orbit term; '
      f's = {s:.2f} +- {se:.2f}; -m1/m2 = {-m1/m2:.2f}')

# duration
T = np.array([r['T14'] for r in S]); Te = np.array([(r['T14_hi'] - r['T14_lo']) / 2 for r in S])
Xt = np.vstack([np.ones_like(yr), yr - 2022.0]).T
ct, cte, chit = wls(Xt, T, 1 / Te**2)
cte = cte * np.sqrt(max(1, chit / (len(T) - 2)))
print(f'T14 slope {ct[1]:.2f} +- {cte[1]:.2f} min/yr (chi2 {chit:.1f}/{len(T)-2}), {len(T)} sectors')

d = dep[dep.flux == 'pdc']
fig, ax = plt.subplots(3, 1, figsize=(7.2, 8.6), sharex=True)
tt = np.linspace(jd.min() - 120, jd.max() + 120, 1500); ty = 2000 + (tt - 2451545.0) / 365.25
yy = off - X0 @ c1[:2]
ax[0].errorbar(yr, yy, eoff * infl, fmt='o', ms=4, color='#333333', ecolor='#999999', lw=1, label='TESS, one point per sector')
ax[0].plot(ty, dtA(tt), '-', color='#c06030', lw=1.5, label='expected if the eclipses were on the bright star (s = +1)')
ax[0].plot(ty, -m1 / m2 * dtA(tt), '--', color='#3070b0', lw=1.5, label=f'expected if they are in the companion pair (s = {-m1/m2:.2f})')
ax[0].set_ylabel('eclipse time offset (min)')
ax[0].set_title(f'a  eclipse times vs the Gaia DR4 orbit (P {P:.0f} d): fitted s = {s:.2f} $\\pm$ {se:.2f}', fontsize=9, loc='left')
ax[0].legend(fontsize=7, loc='upper left', frameon=False)
ax[1].errorbar(yr, T, Te, fmt='o', ms=4, color='#333333', ecolor='#999999', lw=1)
yl = np.linspace(yr.min() - 0.2, yr.max() + 0.2, 10)
ax[1].plot(yl, ct[0] + ct[1] * (yl - 2022.0), '-', color='#3070b0', lw=1.2)
ax[1].set_ylabel('eclipse duration T14 (min)')
ax[1].set_title(f'b  duration: {ct[1]:.2f} $\\pm$ {cte[1]:.2f} min/yr', fontsize=9, loc='left')
ax[2].errorbar(d.year, d.dep * 1e3, d.dep_e * 1e3, fmt='o', ms=4, color='#333333', ecolor='#999999', lw=1)
ax[2].set_ylabel('eclipse depth (ppt)'); ax[2].set_xlabel('year')
ax[2].set_title('c  depth per sector (PDC)', fontsize=9, loc='left')
for a in ax:
    a.grid(alpha=0.25, lw=0.5)
fig.text(0.01, 0.005, 'TOI-124 = TIC 29831208 = Gaia DR4 4656539225192186112; TESS 2-min SPOC PDC light curves (2018-2025); '
         'orbit and masses: Gaia DR4 (ESA/Gaia/DPAC).', fontsize=6, color='#555555')
fig.tight_layout(rect=(0, 0.015, 1, 1))
out = os.path.join(ROOT, 'figures', f'{SID}_eclipses.png')
fig.savefig(out, dpi=150); print('wrote', os.path.relpath(out, ROOT))
