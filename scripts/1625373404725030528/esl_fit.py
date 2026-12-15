"""Independent timing check of TOI-1131.01: per-transit TESS mid-times from the public ESL table (K. Pearson, Exoplanet Science Lab,
GitHub pearsonkyle/Exoplanet-Science-Lab-data, tess/esl_tess_times.csv, commit 60eb467) against the DPAC DR4 SB1 orbit of the host.
Model: T_n = T0 + n P + s * dtA(T_n); dtA = light-travel delay of the RV star from the DR4 SB1 elements (same formula as the timing model of note 8).
Data only; usage: python3 -I esl_fit.py ESL_CSV ORBIT_CSV MASSES_CSV"""
import sys, numpy as np, pandas as pd
esl, orb, mas = sys.argv[1:4]
REF = 2457936.875; C_AU_MIN = 499.004784 / 60; AU_KM = 1.495978707e8
o = pd.read_csv(orb, dtype={'source_id': str}); r = o[(o.source_id == '1625373404725030528') & (o.solution_type == 'SB1')].iloc[0]
m = pd.read_csv(mas, dtype={'source_id': str}); m = m[m.source_id == '1625373404725030528'].iloc[0]; m1, m2 = float(m.m1), float(m.m2)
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
d['bad'] = d['bad'].astype(str); print('rows', len(d), 'bad-nonempty', int((d.bad != '').sum()), 'sectors', d.sector.nunique(),
      'authors', d.author.value_counts().to_dict())
n = d.epoch.values.astype(float); t = d.bjd_tdb.values; e = d.err_days.values * 1440
def fit(n, t, e, dd):
    X = np.column_stack([np.ones_like(n), n, dd]) if dd is not None else np.column_stack([np.ones_like(n), n])
    tm = t * 1440; w = 1 / e; c, *_ = np.linalg.lstsq(X * w[:, None], tm * w, rcond=None); res = tm - X @ c
    chi = float(np.sum((res * w) ** 2)); cov = np.linalg.pinv((X * w[:, None]).T @ (X * w[:, None])); return c, np.sqrt(np.diag(cov)), chi, len(t) - X.shape[1], res
def report(lbl, n, t, e):
    c, ce, chi, dof, res = fit(n, t, e, dtA(t)); c0, _, chi0, dof0, _ = fit(n, t, e, None)
    f = np.sqrt(max(1, chi / dof)); print(f'{lbl}: N {len(t)}  s = {c[2]:+.3f} +- {ce[2]:.3f} (raw) +- {ce[2]*f:.3f} (x{f:.2f})  z {c[2]/(ce[2]*f):+.1f}'
          f'  chi2 {chi:.1f}/{dof} with orbit, {chi0:.1f}/{dof0} without; P {c[1]:.7f} d')
    return c[2], ce[2] * f
print('m1 %.3f m2 %.3f  expected s: +1 (RV star), -m1/m2 = %.3f (companion)' % (m1, m2, -m1 / m2))
s_all, e_all = report('all transits', n, t, e)
g = d.bad == ''; report('unflagged only', n[g], t[g], e[g]) if g.sum() > 10 else None
# per-sector means (weighted) of the residual from a linear ephemeris, then fit
c, _, _, _, _ = fit(n, t, e, None); oc = t * 1440 - (c[0] + c[1] * n); d = d.assign(oc=oc, w=1 / e ** 2, t=t)
S = d.groupby('sector').apply(lambda x: pd.Series(dict(t=np.average(x.t, weights=x.w), oc=np.average(x.oc, weights=x.w),
      err=1 / np.sqrt(x.w.sum()), sd=np.std(x.oc), N=len(x)))).reset_index()
X = np.column_stack([np.ones(len(S)), (S.t - S.t.mean()) / 365.25, dtA(S.t.values)]); w = 1 / S.err.values
cc, *_ = np.linalg.lstsq(X * w[:, None], S.oc.values * w, rcond=None); res = S.oc.values - X @ cc; chi = float(np.sum((res * w) ** 2))
cov = np.linalg.pinv((X * w[:, None]).T @ (X * w[:, None])); se = np.sqrt(cov[2, 2]); dof = len(S) - 3; f = np.sqrt(max(1, chi / dof))
X0 = X[:, :2]; c0, *_ = np.linalg.lstsq(X0 * w[:, None], S.oc.values * w, rcond=None); chi0 = float(np.sum(((S.oc.values - X0 @ c0) * w) ** 2))
print(f'per-sector means: {len(S)} sectors  s = {cc[2]:+.3f} +- {se*f:.3f} (x{f:.2f})  chi2 {chi:.1f}/{dof} with orbit, {chi0:.1f}/{dof+1} linear only')
# nulls: shifted T_peri and scaled P, per-transit fit
zs = []
for k in range(1, 12):
    dd = dtA(t, dTp=k * r.period / 12); c2, ce2, chi2, dof2, _ = fit(n, t, e, dd); zs.append(abs(c2[2] / (ce2[2] * np.sqrt(max(1, chi2 / dof2)))))
for pf in (0.5, 2.0, 1.3):
    dd = dtA(t, Pf=pf); c2, ce2, chi2, dof2, _ = fit(n, t, e, dd); zs.append(abs(c2[2] / (ce2[2] * np.sqrt(max(1, chi2 / dof2)))))
print('nulls |z| (11 T_peri shifts, P x0.5, x2, x1.3):', ' '.join('%.1f' % z for z in zs), '; max %.1f vs |z| %.1f' % (max(zs), abs(s_all / e_all)))
S.to_csv(sys.stdout.name if False else '/dev/null')
S.round(5).to_csv(sys.argv[4] if len(sys.argv) > 4 else '/dev/null', index=False)
