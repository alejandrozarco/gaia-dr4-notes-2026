"""runB.py: secondary run B of the rule (deviations_log E5). The orbit refitted without the 2016 transits with note 7's fold_test.py
fit (the fit function below is copied from srcfit/fold_test.py; changes: it also returns the fit internals, and the companion-mass
Monte Carlo is left out), and the same code on all data ("B0"). Each refit must reproduce fold_test.py's printed line (data file 10).
Then: full 12-parameter covariance from the numerical Jacobian (fold_test's weights and jitter), 400 draws of (A, B, F, G, P, e, T0),
the along-scan photocentre at the 24 DR3-window transits, the equal-weight 5-parameter fit (sim.py), z and verdict with the refit's own
parallax/pm as the reference (E5), and with the DR4 catalogue reference as a variant. Writes out/runB_*.csv and out/runB_results.txt."""
import sys, os, json; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
from astropy.io.votable import parse_single_table
from scipy.optimize import least_squares
import sim, epoch
LOG = []
def PR(s): print(s, flush=True); LOG.append(s)
# ---- data selection copied from fold_test.py ----
tab = parse_single_table(sim.SRC + '/EPOCH_ASTROMETRY_DR4_3431656505612377856.xml').to_table()
YR = 365.25 * 86400e9
F = lambda x: np.ma.filled(np.ma.asarray(x).astype('float64'), np.nan)
T, TH, FAL, Wv, SW, TID = [], [], [], [], [], []
for r in tab:
    tt, a, ww, s = F(r['obs_time_tcb']), F(r['scan_pos_angle']), F(r['centroid_pos_al']), F(r['centroid_pos_error_al'])
    used = np.ma.filled(np.ma.asarray(r['used_by_agis_al']), False)
    for k in range(len(ww)):
        if used[k] and np.isfinite(ww[k]) and np.isfinite(s[k]) and np.isfinite(a[k]):
            T.append((tt[k] + float(r['obs_time_bary_corr'])) / YR - 7.5); TH.append(a[k]); FAL.append(float(r['parallax_factor_al']))
            Wv.append(ww[k]); SW.append(s[k]); TID.append(int(r['transit_id']))
T, TH, FAL, Wv, SW, TID = map(np.array, (T, TH, FAL, Wv, SW, TID))
YEAR = T + 2017.5

# ---- fit() copied from fold_test.py; returns internals; no mass Monte Carlo ----
def fit(mask, P0=952.3, label=''):
    t, th, fal, w, sw = T[mask], TH[mask], FAL[mask], Wv[mask], SW[mask]
    s, c = np.sin(np.radians(th)), np.cos(np.radians(th)); A5 = np.c_[s, c, fal, s * t, c * t]
    def design(P, e, T0):
        M = 2 * np.pi * ((t * 365.25 - T0) / P % 1.0); E = M.copy()
        for _ in range(60): E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
        x, y = np.cos(E) - e, np.sqrt(1 - e * e) * np.sin(E)
        return np.c_[A5, c * x, s * x, c * y, s * y]
    def lin(A, jit):
        Wt = 1 / (sw ** 2 + jit ** 2); N = A.T @ (A * Wt[:, None]); cov = np.linalg.inv(N); p = cov @ (A.T @ (Wt * w))
        res = w - A @ p; return p, cov, float(np.sum(Wt * res ** 2))
    def resid(q, jit):
        A = design(q[0], min(max(q[1], 0), 0.95), q[2]); p, cov, chi = lin(A, jit); return (w - A @ p) / np.sqrt(sw ** 2 + jit ** 2)
    XS = [P0 * 1e-4, 0.01, P0 * 0.01]
    def best_at(jit):
        b = None
        for e0 in (0.02, 0.1, 0.3):
            for T0 in np.linspace(-0.5, 0.5, 9) * P0:
                f = least_squares(resid, [P0, e0, T0], args=(jit,), x_scale=XS, bounds=([P0 * 0.5, 0, -3 * P0], [P0 * 2, 0.95, 3 * P0]))
                if b is None or f.cost < b.cost: b = f
        return b
    dof = len(w) - 12; jit = 0.0; b = best_at(0.0); p, cov, chi = lin(design(*b.x), 0.0)
    if chi / dof > 1:
        lo, hi = 0.0, 6.0
        for _ in range(30):
            jit = (lo + hi) / 2; f = least_squares(resid, b.x, args=(jit,), x_scale=XS, bounds=([P0 * 0.5, 0, -3 * P0], [P0 * 2, 0.95, 3 * P0]))
            chij = lin(design(*f.x), jit)[2]; lo, hi = (jit, hi) if chij / dof > 1 else (lo, jit)
        b = best_at(jit)
    P, e, T0 = b.x; p, cov, chi = lin(design(P, e, T0), jit)
    J = b.jac; sP = float(np.sqrt(np.diag(np.linalg.inv(J.T @ J)))[0])
    def campbell(q):
        A_, B_, F_, G_ = q[5:9]; u = (A_**2 + B_**2 + F_**2 + G_**2) / 2; v = A_ * G_ - B_ * F_
        a0 = np.sqrt(u + np.sqrt(max(u * u - v * v, 0))); return a0, np.degrees(np.arccos(np.clip(v / a0 ** 2, -1, 1)))
    a0, inc = campbell(p)
    out = {'label': label, 'n': int(mask.sum()), 'span_d': float((t.max() - t.min()) * 365.25), 'P': P, 'sP': sP, 'e': e, 'a0': a0,
           'inc': inc, 'plx': p[2], 'splx': float(np.sqrt(cov[2, 2])), 'jit': jit, 'chi': chi, 'dof': dof}
    # --- added: full 12-parameter covariance (5 astrometric + A, B, F, G + P, e, T0) from the numerical Jacobian, fold_test weights
    Wt = 1 / (sw ** 2 + jit ** 2)
    def model(q):
        return design(q[9], q[10], q[11]) @ q[:9]
    q0 = np.r_[p, P, e, T0]; Jf = np.empty((len(w), 12)); Jf[:, :9] = design(P, e, T0)
    for k, h in zip((9, 10, 11), (0.05, 1e-4, 0.05)):
        qp, qm = q0.copy(), q0.copy(); qp[k] += h; qm[k] -= h; Jf[:, k] = (model(qp) - model(qm)) / (2 * h)
    covf = np.linalg.inv(Jf.T @ (Jf * Wt[:, None]))
    out.update(q0=q0, covf=covf)
    return out

def line(o):
    return ('%-10s n %3d span %4.0f d | P %6.1f +- %4.1f e %.2f a0 %5.2f i %4.1f plx %5.2f +- %.2f jit %.2f'
            % (o['label'], o['n'], o['span_d'], o['P'], o['sP'], o['e'], o['a0'], o['inc'], o['plx'], o['splx'], o['jit']))

yrs = np.floor(YEAR).astype(int)
PR('CCD observations per calendar year: ' + ', '.join('%d: %d (%d transits)' % (y, (yrs == y).sum(), len(set(TID[yrs == y]))) for y in sorted(set(yrs))))
B0 = fit(np.ones(len(T), bool), label='all'); PR(line(B0))
PR('   fold_test.py data file 10:  all  n 486 span 1663 d | P  952.3 +-  8.8 e 0.11 a0 18.33 i 75.9 plx 10.21 +- 0.52 jit 2.25')
B = fit(yrs != 2016, label='drop 2016'); PR(line(B))
PR('   fold_test.py data file 10:  drop 2016  n 433 span 1663 d | P  993.8 +- 25.0 e 0.14 a0 17.26 i 78.6 plx 11.28 +- 0.67 jit 2.52')

o, g, d3, d2 = sim.rows()
trd = epoch.load(sim.SRC + '/EPOCH_ASTROMETRY_DR4_3431656505612377856.xml')[2]
trd = trd[trd.n_used > 0]
w3 = trd[(trd.jd_obs >= sim.DR3WIN[0]) & (trd.jd_obs <= sim.DR3WIN[1])].sort_values('jd_obs').reset_index(drop=True)
assert len(w3) == 24
JD = w3.jd_bary.values; TH3 = w3.th.values; F3 = w3.fal.values
M5, s3, c3 = sim.design5(JD, TH3, F3)
v3 = np.array([d3.parallax, d3.pmra, d3.pmdec]); e3 = np.array([d3.parallax_error, d3.pmra_error, d3.pmdec_error])
dr4 = np.array([g.parallax, g.pmra, g.pmdec]); e4 = np.array([g.parallax_error, g.pmra_error, g.pmdec_error])
aen3 = float(d3.astrometric_excess_noise)
results = {}
for lab, Rf, seed in (('B_drop2016', B, 20261224), ('B0_all_data_refit', B0, 20261225)):
    q0, cf = Rf['q0'], Rf['covf']
    sd = np.sqrt(np.diag(cf))
    PR(f'{lab}: full-covariance errors: plx {sd[2]:.3f}, pmra {sd[3]:.3f}, pmdec {sd[4]:.3f}; A,B,F,G {", ".join(f"{q0[k]:.3f}+-{sd[k]:.3f}" for k in range(5, 9))}; '
       f'P {q0[9]:.1f}+-{sd[9]:.1f}, e {q0[10]:.3f}+-{sd[10]:.3f}, T0 {q0[11]:.1f}+-{sd[11]:.1f}; pm ({q0[3]:.3f}, {q0[4]:.3f})')
    rng = np.random.default_rng(seed)
    X = rng.multivariate_normal(q0[5:], cf[5:, 5:], 400)
    ok = X[:, 4] > 0; X = X[ok]; X[:, 5] = np.clip(X[:, 5], 0, 0.98)
    PR(f'   draws kept {len(X)} of 400; e clipped at 0 in {int(np.sum(X[:, 5] == 0))}')
    pred = np.empty((len(X), 4))
    for k in range(len(X)):
        A_, B_, F_, G_, Pk, ek, Tk = X[k]
        Xo, Yo = sim.orbit.XY(JD, np.array([Pk]), np.array([ek]), np.array([Tk]))
        dra, ddec = B_ * Xo[0] + G_ * Yo[0], A_ * Xo[0] + F_ * Yo[0]
        p, r, aen = sim.fit5(M5, s3 * dra + c3 * ddec); pred[k] = (p[4], p[2], p[3], aen)
    pd.DataFrame(pred, columns=['d_parallax', 'd_pmra', 'd_pmdec', 'aen_proxy']).to_csv(sim.OUT + f'/runB_{lab}_draws.csv', index=False)
    ref = np.array([q0[2], q0[3], q0[4]]); eref = sd[2:5]
    r_own = sim.summarize(pred, v3 - ref, np.sqrt(e3 ** 2 + eref ** 2), aen3); results[lab + '_own_reference'] = r_own
    PR(sim.fmt(r_own, f'{lab}, reference = its own parallax/pm ({ref[0]:.3f}, {ref[1]:.3f}, {ref[2]:.3f})'))
    r_cat = sim.summarize(pred, v3 - dr4, np.sqrt(e3 ** 2 + e4 ** 2), aen3); results[lab + '_catalogue_reference'] = r_cat
    PR(sim.fmt(r_cat, f'{lab}, variant: reference = DR4 catalogue values'))
open(sim.OUT + '/runB_results.txt', 'w').write('\n'.join(LOG) + '\n')
def clean(x):
    if isinstance(x, dict): return {k: clean(v) for k, v in x.items()}
    if isinstance(x, (np.floating, float)): return float(x)
    if isinstance(x, (np.bool_, bool)): return bool(x)
    return x
json.dump(clean(results), open(sim.OUT + '/runB_results.json', 'w'), indent=1)
