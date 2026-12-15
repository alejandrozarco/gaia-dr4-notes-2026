"""Figure for note 13: per-sector transit-time offsets of TOI-1131.01 (two measurements) with the light-travel delay of the DR4 SB1 orbit.
usage: python3 -I fig.py DTT4_CSV ESL_SECTOR_CSV ORBIT_CSV MASSES_CSV OUT_PNG"""
import sys, numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
a, b, orb, mas, out = sys.argv[1:6]
REF = 2457936.875; C_AU_MIN = 499.004784 / 60; AU_KM = 1.495978707e8
o = pd.read_csv(orb, dtype={'source_id': str}); r = o[(o.source_id == '1625373404725030528') & (o.solution_type == 'SB1')].iloc[0]
m = pd.read_csv(mas, dtype={'source_id': str}); m = m[m.source_id == '1625373404725030528'].iloc[0]; q = float(m.m1) / float(m.m2)
def kep(M, e):
    E = M.copy()
    for _ in range(60): E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    return E
def dtA(jd):
    e = r.eccentricity; w = np.radians(r.arg_periastron); Tp = REF + r.t_periastron
    E = kep(2 * np.pi * (((jd - Tp) / r.period) % 1), e); nu = 2 * np.arctan2(np.sqrt(1 + e) * np.sin(E / 2), np.sqrt(1 - e) * np.cos(E / 2))
    a1 = r.semi_amplitude_primary * 86400 * r.period * np.sqrt(1 - e ** 2) / (2 * np.pi) / AU_KM
    return a1 * C_AU_MIN * ((1 - e ** 2) / (1 + e * np.cos(nu)) * np.sin(nu + w) + e * np.sin(w))
def detrend(jd, y, err):
    X = np.column_stack([np.ones_like(jd), (jd - jd.mean()) / 365.25, dtA(jd)]); w = 1 / err
    c, *_ = np.linalg.lstsq(X * w[:, None], y * w, rcond=None); return y - X[:, :2] @ c[:2], c[2]
A = pd.read_csv(a); A = A[~A.qlpdrop]; jA = 2451544.5 + (A.year.values - 2000) * 365.25; yA, sA = detrend(jA, A.off.values, np.maximum(A.err.values, 0.3))
B = pd.read_csv(b); jB = B.t.values; yB, sB = detrend(jB, B.oc.values, B.err.values)
yr = lambda jd: 2000 + (jd - 2451544.5) / 365.25
tt = np.linspace(min(jA.min(), jB.min()) - 60, max(jA.max(), jB.max()) + 60, 800)
fig, ax = plt.subplots(figsize=(8.4, 4.4))
ax.axhline(0, color='0.85', lw=0.8, zorder=0)
ax.plot(yr(tt), dtA(tt), color='0.45', lw=1.6, label='delay if on the RV star (s = +1)')
ax.plot(yr(tt), -q * dtA(tt), color='#c0392b', lw=1.6, ls='--', label='delay if on the companion (s = -m1/m2 = %.2f)' % -q)
ax.errorbar(yr(jA) - 0.03, yA, np.maximum(A.err.values, 0.3), fmt='o', ms=4.5, color='#1f5fa8', elinewidth=0.9, capsize=0,
            label='per-sector fit, this note (s = %.2f)' % sA)
ax.errorbar(yr(jB) + 0.03, yB, B.err.values, fmt='s', ms=4, mfc='white', color='#d68910', elinewidth=0.9, capsize=0,
            label='ESL per-transit times, sector means (s = %.2f)' % sB)
ax.set_xlabel('year'); ax.set_ylabel('transit-time offset (min)')
ax.set_title('TOI-1131.01: TESS transit times and the Gaia DR4 SB1 orbit (P 1375 d) of the host', fontsize=10)
for sp in ('top', 'right'): ax.spines[sp].set_visible(False)
ax.legend(fontsize=7.5, loc='upper center', bbox_to_anchor=(0.5, -0.17), ncol=2, frameon=False); fig.tight_layout(); fig.savefig(out, dpi=150)
print('s dtt4 %.3f  s esl %.3f' % (sA, sB))
