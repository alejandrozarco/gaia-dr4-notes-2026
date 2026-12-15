"""chi2 per-transit ESL fit: DR4 delay vs shifted/scaled nulls; and best free Keplerian-shape delay over T_peri (profile). usage: ESL ORBIT MASSES"""
import sys, numpy as np, pandas as pd
esl, orb, mas = sys.argv[1:4]
REF = 2457936.875; C_AU_MIN = 499.004784 / 60; AU_KM = 1.495978707e8
o = pd.read_csv(orb, dtype={'source_id': str}); r = o[(o.source_id == '1625373404725030528') & (o.solution_type == 'SB1')].iloc[0]
def kep(M, e):
    E = M.copy()
    for _ in range(60): E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    return E
def dtA(jd, Pf=1.0, dTp=0.0):
    P = r.period * Pf; e = r.eccentricity; w = np.radians(r.arg_periastron); Tp = REF + r.t_periastron + dTp
    E = kep(2 * np.pi * (((jd - Tp) / P) % 1), e); nu = 2 * np.arctan2(np.sqrt(1 + e) * np.sin(E / 2), np.sqrt(1 - e) * np.cos(E / 2))
    a1 = r.semi_amplitude_primary * 86400 * r.period * np.sqrt(1 - e ** 2) / (2 * np.pi) / AU_KM
    return a1 * C_AU_MIN * ((1 - e ** 2) / (1 + e * np.cos(nu)) * np.sin(nu + w) + e * np.sin(w))
d = pd.read_csv(esl, keep_default_na=False); d = d[d.planet == 'TOI-1131.01']
n = d.epoch.values.astype(float); t = d.bjd_tdb.values; e = d.err_days.values * 1440
def chi(dd):
    X = np.column_stack([np.ones_like(n), n] + ([dd] if dd is not None else [])); w = 1 / e
    c, *_ = np.linalg.lstsq(X * w[:, None], t * 1440 * w, rcond=None); return float(np.sum(((t * 1440 - X @ c) * w) ** 2)), c[-1]
c0, _ = chi(None); cr, sr = chi(dtA(t)); print('no orbit chi2 %.1f; DR4 orbit chi2 %.1f (s %.3f); improvement %.1f' % (c0, cr, sr, c0 - cr))
for k in range(1, 12):
    cc, ss = chi(dtA(t, dTp=k * r.period / 12)); print('T_peri + %2d/12 P: chi2 %.1f (dchi2 vs DR4 %+.1f) s %+.2f' % (k, cc, cc - cr, ss))
for pf in (0.5, 2.0, 1.3):
    cc, ss = chi(dtA(t, Pf=pf)); print('P x %.1f: chi2 %.1f (dchi2 vs DR4 %+.1f) s %+.2f' % (pf, cc, cc - cr, ss))
best = min((chi(dtA(t, dTp=x * r.period))[0], x) for x in np.linspace(-0.5, 0.5, 201)); print('T_peri profile: best shift %.3f P, chi2 %.1f' % (best[1], best[0]))
bp = min((chi(dtA(t, Pf=x))[0], x) for x in np.linspace(0.8, 1.25, 181)); print('P profile: best factor %.3f, chi2 %.1f' % (bp[1], bp[0]))
