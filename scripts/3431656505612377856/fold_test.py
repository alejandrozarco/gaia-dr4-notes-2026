"""fold_test.py <EPOCH_ASTROMETRY votable> <out_prefix>: how much the note-7 orbit and companion mass depend on parts of the
time span. Same model and data selection as note 7's orbit_refit.py (used_by_agis_al CCD observations, Thiele-Innes photocentre
orbit, weights 1/(err^2 + jitter^2), jitter set for chi2/dof = 1 on each subset). For each subset: P, e, a0, parallax, and the
dark-companion mass M2 for white-dwarf masses 0.49 / 0.65 / 0.81 Msun (parallax bias -0.048 mas removed, as in note 7), by Monte
Carlo over the linear covariance plus the period error. Subsets: all; drop one calendar year; drop one of K equal-count time
segments (K = 5, 9); drop one transit at a time (jackknife). Repeats the kind of test in W. Myung's Zenodo 24839818."""
import sys, numpy as np
from astropy.io.votable import parse_single_table
from scipy.optimize import least_squares, brentq
tab = parse_single_table(sys.argv[1]).to_table(); OUT = sys.argv[2]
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
BIAS = 0.048; RNG = np.random.default_rng(7)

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
    d = RNG.multivariate_normal(p, cov, 4000); Pd = P + sP * RNG.standard_normal(4000)
    a0d = np.array([campbell(x)[0] for x in d]); plxd = d[:, 2] + BIAS
    out = {'label': label, 'n': int(mask.sum()), 'span_d': float((t.max() - t.min()) * 365.25), 'P': P, 'sP': sP, 'e': e, 'a0': a0,
           'inc': inc, 'plx': p[2], 'splx': float(np.sqrt(cov[2, 2])), 'jit': jit, 'chi': chi, 'dof': dof}
    for M1 in (0.49, 0.65, 0.81):
        ms = []
        for a0_, pl, Pp in zip(a0d, plxd, Pd):
            if pl <= 0: ms.append(np.inf); continue
            fm = (a0_ / pl) ** 3 / (Pp / 365.25) ** 2           # M2^3/(M1+M2)^2 in Msun, dark companion
            g = lambda m2: m2 ** 3 / (M1 + m2) ** 2 - fm
            ms.append(brentq(g, 1e-4, 1e4))
        q = np.percentile(ms, [5, 50, 95]); out['M2_%s' % M1] = q; out['f14_%s' % M1] = float(np.mean(np.array(ms) > 1.4))
    return out

def line(o):
    return ('%-26s n %3d span %4.0f d | P %6.1f +- %4.1f e %.2f a0 %5.2f i %4.1f plx %5.2f +- %.2f jit %.2f | M2 (5/50/95 %%) M1=0.49: %s  0.65: %s  0.81: %s | P(M2>1.4|0.65) %.2f'
            % (o['label'], o['n'], o['span_d'], o['P'], o['sP'], o['e'], o['a0'], o['inc'], o['plx'], o['splx'], o['jit'],
               '/'.join('%.2f' % x for x in o['M2_0.49']), '/'.join('%.2f' % x for x in o['M2_0.65']), '/'.join('%.2f' % x for x in o['M2_0.81']), o['f14_0.65']))

rows = []; L = open(OUT + '_summary.txt', 'w')
def P_(s): print(s, flush=True); L.write(s + '\n'); L.flush()
yrs = np.floor(YEAR).astype(int)
P_('CCD observations per calendar year: ' + ', '.join('%d: %d (%d transits)' % (y, (yrs == y).sum(), len(set(TID[yrs == y]))) for y in sorted(set(yrs))))
allm = np.ones(len(T), bool)
o = fit(allm, label='all'); rows.append(o); P_(line(o))
for y in sorted(set(yrs)):
    o = fit(yrs != y, label='drop %d' % y); rows.append(o); P_(line(o))
order = np.argsort(T)
for K in (5, 9):
    seg = np.empty(len(T), int); seg[order] = np.arange(len(T)) * K // len(T)
    for k in range(K):
        m = seg != k; o = fit(m, label='K=%d drop seg %d (%.2f-%.2f)' % (K, k, YEAR[seg == k].min(), YEAR[seg == k].max())); rows.append(o); P_(line(o))
P_('-- jackknife: drop one transit at a time')
jk = []
for tr in sorted(set(TID)):
    o = fit(TID != tr, label='drop transit %d' % tr); jk.append(o)
    open(OUT + '_jackknife.txt', 'a').write(line(o) + '\n')
m = np.array([o['M2_0.65'][1] for o in jk]); a = np.array([o['a0'] for o in jk]); pl = np.array([o['plx'] for o in jk])
i = np.argsort(m)
P_('jackknife over %d transits, M2 median (M1 0.65): min %.2f max %.2f; a0 %.2f-%.2f; plx %.2f-%.2f' % (len(jk), m.min(), m.max(), a.min(), a.max(), pl.min(), pl.max()))
P_('largest single-transit effects: ' + '; '.join('%s M2 %.2f (%.2f)' % (jk[k]['label'], m[k], YEAR[TID == int(jk[k]['label'].split()[-1])].mean()) for k in list(i[:3]) + list(i[-3:])))
L.close()
