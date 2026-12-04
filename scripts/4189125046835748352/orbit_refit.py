"""orbit_refit.py <EPOCH_ASTROMETRY votable> <Pmin_d> <Pmax_d>
Refit of Gaia DR4 epoch astrometry with one Keplerian photocentre orbit, then tests for anything left over (acceleration, a
second period, scan-angle harmonics, the two halves of the time span). Conventions of the DR4 data model: along-scan
abscissa w = sin(theta) (dra* + pmra t) + cos(theta) (ddec + pmdec t) + parallax * parallax_factor_al, t in Julian years from
2017.5; Thiele-Innes constants with Dec = A x + F y, RA* = B x + G y. Only CCD observations with used_by_agis_al are used;
weights 1/(centroid_pos_error_al^2 + jitter^2). A check on public data; not a DPAC product."""
import sys, numpy as np
from astropy.io.votable import parse_single_table
from scipy.optimize import least_squares
tab = parse_single_table(sys.argv[1]).to_table()
YR = 365.25 * 86400e9
F = lambda x: np.ma.filled(np.ma.asarray(x).astype('float64'), np.nan)
t, th, fal, w, sw, tid = [], [], [], [], [], []
for r in tab:
    tt, a, ww, s = F(r['obs_time_tcb']), F(r['scan_pos_angle']), F(r['centroid_pos_al']), F(r['centroid_pos_error_al'])
    used = np.ma.filled(np.ma.asarray(r['used_by_agis_al']), False)
    for k in range(len(ww)):
        if used[k] and np.isfinite(ww[k]) and np.isfinite(s[k]) and np.isfinite(a[k]):
            t.append((tt[k] + float(r['obs_time_bary_corr'])) / YR - 7.5); th.append(a[k]); fal.append(float(r['parallax_factor_al']))
            w.append(ww[k]); sw.append(s[k]); tid.append(int(r['transit_id']))
t, th, fal, w, sw, tid = map(np.array, (t, th, fal, w, sw, tid))
s, c = np.sin(np.radians(th)), np.cos(np.radians(th))
print(f'transits {len(tab)}, used CCD observations {len(w)} in {len(set(tid))} transits; span {t.min()+2017.5:.2f}-{t.max()+2017.5:.2f} = {(t.max()-t.min())*365.25:.0f} d;'
      f' median centroid error {np.median(sw):.2f} mas; AGIS single-star excess noise {float(tab["agis_source_excess_noise"][0]):.2f} mas')
A5 = np.c_[s, c, fal, s * t, c * t]
def kep(P, e, T0):
    M = 2 * np.pi * ((t * 365.25 - T0) / P % 1.0); E = M.copy()
    for _ in range(60): E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    return np.cos(E) - e, np.sqrt(1 - e * e) * np.sin(E)
def lin(A, jit=0.0):
    W = 1 / (sw ** 2 + jit ** 2); N = A.T @ (A * W[:, None]); cov = np.linalg.inv(N); p = cov @ (A.T @ (W * w))
    res = w - A @ p; return p, cov, res, float(np.sum(W * res ** 2))
def orbit_design(P, e, T0, extra=None):
    x, y = kep(P, e, T0)
    A = np.c_[A5, c * x, s * x, c * y, s * y]   # Dec = A x + F y ; RA* = B x + G y  -> columns A, B, F, G
    return A if extra is None else np.c_[A, extra]
p5, cov5, r5, chi5 = lin(A5); print(f'5-parameter single star: chi2 {chi5:.0f} for {len(w)-5} dof; plx {p5[2]:.3f}, pm ({p5[3]:.2f}, {p5[4]:.2f})')
# period scan, circular orbit
PMIN, PMAX = float(sys.argv[2]), float(sys.argv[3])
Ps = np.exp(np.linspace(np.log(PMIN), np.log(PMAX), 40000)); ch = []
for P in Ps:
    ph = 2 * np.pi * t * 365.25 / P; A = np.c_[A5, c * np.cos(ph), s * np.cos(ph), c * np.sin(ph), s * np.sin(ph)]; ch.append(lin(A)[3])
ch = np.array(ch); o = np.argsort(ch)
print('circular-orbit period scan, best periods (d) and chi2:', [(round(float(Ps[i]), 3), round(float(ch[i]))) for i in o[:1]], '; best more than 10 % away:',
      [(round(float(Ps[i]), 3), round(float(ch[i]))) for i in o if abs(Ps[i] / Ps[o[0]] - 1) > 0.1][:1])
XS = [Ps[o[0]] * 1e-4, 0.01, Ps[o[0]] * 0.01]
def resid(q, jit=0.0, extra=None):
    A = orbit_design(q[0], min(max(q[1], 0), 0.95), q[2], extra); p, cov, res, chi = lin(A, jit); return res / np.sqrt(sw ** 2 + jit ** 2)
best = None
for e0 in (0.02, 0.1, 0.3):
    for T0 in np.linspace(-0.5, 0.5, 9) * Ps[o[0]]:
        f = least_squares(resid, [Ps[o[0]], e0, T0], x_scale=XS)
        if best is None or f.cost < best.cost: best = f
P, e, T0 = best.x; e = abs(e)
def campbell(p):
    A_, B_, F_, G_ = p[5:9]; u = (A_**2 + B_**2 + F_**2 + G_**2) / 2; v = A_ * G_ - B_ * F_
    a0 = np.sqrt(u + np.sqrt(max(u * u - v * v, 0))); inc = np.degrees(np.arccos(v / a0 ** 2)); return a0, inc
A = orbit_design(P, e, T0); p, cov, res, chi = lin(A); dof = len(w) - 12
# jitter that gives chi2/dof = 1
jit = 0.0
if chi / dof > 1:
    lo, hi = 0.0, 5.0
    for _ in range(50):
        jit = (lo + hi) / 2; f = least_squares(resid, [P, e, T0], args=(jit,), x_scale=XS); A = orbit_design(*f.x); pj, covj, resj, chij = lin(A, jit)
        lo, hi = (jit, hi) if chij / dof > 1 else (lo, jit)
    P, e, T0 = f.x; e = abs(e); A = orbit_design(P, e, T0); p, cov, res, chi = lin(A, jit)
J = least_squares(resid, [P, e, T0], args=(jit,), x_scale=XS).jac; nl = np.sqrt(np.diag(np.linalg.inv(J.T @ J)))
# Monte Carlo errors on a0, i from the linear covariance (P, e, T0 fixed)
draws = np.random.default_rng(1).multivariate_normal(p, cov, 20000); ai = np.array([campbell(d) for d in draws])
a0, inc = campbell(p)
print(f'one orbit: chi2 {chi:.0f} for {dof} dof with jitter {jit:.2f} mas (chi2 without jitter {lin(orbit_design(P, e, T0))[3]:.0f});')
print(f'  P {P:.4f} +- {nl[0]:.4f} d, e {e:.3f} +- {nl[1]:.3f}, T0 {T0:.2f} d, a0 {a0:.3f} +- {ai[:,0].std():.3f} mas, i {inc:.2f} +- {ai[:,1].std():.2f} deg,'
      f' plx {p[2]:.3f} +- {np.sqrt(cov[2,2]):.3f}, pm ({p[3]:.3f}, {p[4]:.3f})')
print('  Thiele-Innes A, B, F, G (mas): ' + ', '.join(f'{v:.3f} +- {x:.3f}' for v, x in zip(p[5:9], np.sqrt(np.diag(cov))[5:9])))
# per-transit residuals
ut = np.unique(tid); tr_t = np.array([t[tid == u].mean() for u in ut]); W = 1 / (sw ** 2 + jit ** 2)
tr_r = np.array([np.sum(W[tid == u] * res[tid == u]) / np.sum(W[tid == u]) for u in ut]); tr_e = np.array([1 / np.sqrt(np.sum(W[tid == u])) for u in ut])
print(f'  residuals per transit: rms {tr_r.std():.2f} mas, median error {np.median(tr_e):.2f} mas, largest |res|/err {np.max(np.abs(tr_r / tr_e)):.1f}; rms per CCD {res.std():.2f} mas')
# acceleration on top of the orbit
Aacc = orbit_design(P, e, T0, np.c_[s * t * t / 2, c * t * t / 2]); pa, cova, ra_, chia = lin(Aacc, jit)
acc = pa[-2:]; ea = np.sqrt(np.diag(cova))[-2:]; print(f'acceleration added: ({acc[0]:.2f} +- {ea[0]:.2f}, {acc[1]:.2f} +- {ea[1]:.2f}) mas/yr^2, delta chi2 {chi - chia:.1f} for 2 parameters')
# second (circular) period on top of the orbit: delta chi2 for 4 parameters
P2 = np.exp(np.linspace(np.log(PMIN), np.log(PMAX), 6000)); P2 = P2[np.abs(P2 / P - 1) > 0.03]; d2 = []
for q in P2:
    ph = 2 * np.pi * t * 365.25 / q; d2.append(chi - lin(orbit_design(P, e, T0, np.c_[c * np.cos(ph), s * np.cos(ph), c * np.sin(ph), s * np.sin(ph)]), jit)[3])
d2 = np.array(d2); k = np.argsort(-d2)[:5]
print('second circular signal on top of the orbit: largest delta chi2 (4 parameters):', [(round(float(P2[i]), 1), round(float(d2[i]), 1)) for i in k], f'; median delta chi2 {np.median(d2):.1f}, 99.9th percentile {np.percentile(d2, 99.9):.1f}')
# scan-angle harmonics (terms in cos and sin of n*theta, n = 2..5; n = 1 is the position offset itself)
th_r = np.radians(th); Hn = lambda ns: np.column_stack([f(n * th_r) for n in ns for f in (np.cos, np.sin)])
ch5j = lin(A5, jit)[3]; chHj = lin(np.c_[A5, Hn((2, 3, 4, 5))], jit)[3]
print(f'scan-angle harmonics, same weights (jitter {jit:.2f} mas): single star chi2 {ch5j:.0f}; single star + harmonics n=2..5 (8 parameters) chi2 {chHj:.0f};'
      f' orbit (7 parameters) chi2 {chi:.0f}')
for ns in ((2,), (3,), (5,), (2, 3, 4, 5)):
    ph_, covh, rh, chih = lin(orbit_design(P, e, T0, Hn(ns)), jit); k = 2 * len(ns)
    amp = ', '.join(f'n={n}: {np.hypot(ph_[-k + 2 * j], ph_[-k + 2 * j + 1]):.3f}' for j, n in enumerate(ns))
    print(f'  orbit + harmonics n={",".join(map(str, ns))}: delta chi2 {chi - chih:.1f} for {k} parameters; amplitudes (mas) {amp}')
ph_, covh, rh, chih = lin(orbit_design(P, e, T0, Hn((2, 3, 4, 5))), jit)
print(f'  orbit + harmonics n=2..5: a0 {campbell(ph_)[0]:.3f} mas, i {campbell(ph_)[1]:.1f} deg')
# orbit refitted in each half of the time span (P, e, T0 fixed)
tm = np.median(t); half = []
for lab, m in (('first half', t < tm), ('second half', t >= tm)):
    Wm = 1 / (sw[m] ** 2 + jit ** 2); Am = A[m]; cm = np.linalg.inv(Am.T @ (Am * Wm[:, None])); pm_ = cm @ (Am.T @ (Wm * w[m])); half.append((pm_, cm))
    dm = np.random.default_rng(2).multivariate_normal(pm_, cm, 20000); am = np.array([campbell(d) for d in dm])
    print(f'  {lab} ({m.sum()} obs): Thiele-Innes ' + ', '.join(f'{v:.3f} +- {x:.3f}' for v, x in zip(pm_[5:9], np.sqrt(np.diag(cm))[5:9]))
          + f'; a0 {campbell(pm_)[0]:.3f} +- {am[:,0].std():.3f} mas, i {campbell(pm_)[1]:.1f} +- {am[:,1].std():.1f} deg')
d = half[0][0][5:9] - half[1][0][5:9]; C = half[0][1][5:9, 5:9] + half[1][1][5:9, 5:9]
print('  difference between the halves in A, B, F, G, in units of its error: ' + ', '.join(f'{v / np.sqrt(x):.1f}' for v, x in zip(d, np.diag(C)))
      + f'; chi2 of the four differences together {float(d @ np.linalg.inv(C) @ d):.1f} (4 dof)')
