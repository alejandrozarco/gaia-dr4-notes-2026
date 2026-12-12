"""D1d permutation null for star B (out/deepB/rule.txt). Data preparation, weights, clipping and models copied from
code/epoch_refit.py (same CCD selection, jitter 0.097 mas, one 5-sigma clip on the 5p fit). Fake data = 5p model + whole-transit
residual blocks (residual and weight together) permuted among transits with the same CCD count. Each data set (real first, then
N permutations) is fitted with the same COARSE procedure: P 100-8000 d (150 log steps), e 0-0.9 (step 0.1), 36 phases, then
Nelder-Mead refine. Statistics dBIC(9p - orbit), dchi2(5p - orbit).
usage: python -I deepB_perm_null.py <xml> <outdir> <N> [seed]"""
import sys, json, time, numpy as np, pandas as pd
from astropy.io.votable import parse_single_table
from scipy.optimize import minimize
xml, out, NPERM = sys.argv[1], sys.argv[2], int(sys.argv[3]); seed = int(sys.argv[4]) if len(sys.argv) > 4 else 7
JIT = 0.097; YR = 365.25 * 86400e9
tab = parse_single_table(xml).to_table()
rows = []
for r in tab:
    F = lambda x: np.ma.filled(np.ma.asarray(x).astype('float64'), np.nan)
    tt = F(r['obs_time_tcb']); th = F(r['scan_pos_angle']); w = F(r['centroid_pos_al']); sw = F(r['centroid_pos_error_al'])
    used = np.ma.filled(np.ma.asarray(r['used_by_agis_al']), False); cf = F(r['colour_factor_al'])
    for k in range(len(w)):
        rows.append(dict(tr=int(r['transit_id']), t=(tt[k] + float(r['obs_time_bary_corr'])) / YR - 7.5, theta=th[k],
                         f=float(r['parallax_factor_al']), cf=cf[k] if k < len(cf) else np.nan, w=w[k], sw=sw[k],
                         used=bool(used[k]) if k < len(used) else False))
c = pd.DataFrame(rows)
c = c[c.used & np.isfinite(c.w) & np.isfinite(c.sw) & np.isfinite(c.theta) & np.isfinite(c.cf)].reset_index(drop=True)
S, C = np.sin(np.radians(c.theta.values)), np.cos(np.radians(c.theta.values))
t = c.t.values; f = c.f.values; cf = c.cf.values; w = c.w.values
W = 1 / (c.sw.values ** 2 + JIT ** 2)
base = np.c_[S, C, f, S * t, C * t, -cf]
def wls(A, y, Wt):
    N = A.T @ (A * Wt[:, None]); p = np.linalg.solve(N, A.T @ (Wt * y)); r = y - A @ p
    return p, float(np.sum(Wt * r * r)), r
p, chi, r = wls(base, w, W); keep = np.abs(r) * np.sqrt(W) < 5 * np.sqrt(chi / (len(w) - 6))
c = c[keep].reset_index(drop=True); S, C, t, f, cf, w, W = S[keep], C[keep], t[keep], f[keep], cf[keep], w[keep], W[keep]
base = base[keep]; P9 = np.c_[base, S * t * t / 2, C * t * t / 2, S * t ** 3 / 6, C * t ** 3 / 6]
tr = c.tr.values; n = len(w); lnN = np.log(n)
def kep(M, e):
    E = M + e * np.sin(M)
    for _ in range(40): E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    return E
def od(P_d, e, phi):
    M = 2 * np.pi * (t * 365.25 / P_d - phi); E = kep(np.mod(M, 2 * np.pi), e)
    x = np.cos(E) - e; y = np.sqrt(1 - e * e) * np.sin(E)
    return np.c_[C * x, S * x, C * y, S * y]
PG = np.exp(np.linspace(np.log(100), np.log(8000), 150)); EG = np.arange(0, 0.91, 0.1); PH = np.arange(36) / 36
def fit_all(y, Wt):
    c5 = wls(base, y, Wt)[1]; c9 = wls(P9, y, Wt)[1]
    best = (np.inf, None)
    for P_d in PG:
        for e in EG:
            for ph in PH:
                ch = wls(np.c_[base, od(P_d, e, ph)], y, Wt)[1]
                if ch < best[0]: best = (ch, (P_d, e, ph))
    def fn(q):
        P_d, e, ph = q
        if not (0 <= e < 0.95 and 50 < P_d < 20000): return 1e12
        return wls(np.c_[base, od(P_d, e, ph)], y, Wt)[1]
    m = minimize(fn, list(best[1]), method='Nelder-Mead', options=dict(xatol=1e-6, fatol=1e-6, maxiter=3000))
    co = min(m.fun, best[0]); Pb = m.x[0] if m.fun <= best[0] else best[1][0]
    return dict(chi5=c5, chi9=c9, chio=co, P=float(Pb), dBIC=(c9 + 10 * lnN) - (co + 13 * lnN), d5=c5 - co)
p5, _, r5 = wls(base, w, W); model5 = base @ p5
ut, inv = np.unique(tr, return_inverse=True); size = np.bincount(inv)
blocks = [np.where(inv == k)[0] for k in range(len(ut))]
rng = np.random.default_rng(seed); res = []
t0 = time.time()
real = fit_all(w, W); real['kind'] = 'real'; res.append(real); print('real', real, flush=True)
for b in range(NPERM):
    y = model5.copy(); Wt = W.copy()
    for s_ in np.unique(size):
        ks = np.where(size == s_)[0]; perm = rng.permutation(ks)
        for k_to, k_from in zip(ks, perm):
            y[blocks[k_to]] = model5[blocks[k_to]] + r5[blocks[k_from]]; Wt[blocks[k_to]] = W[blocks[k_from]]
    rr = fit_all(y, Wt); rr['kind'] = f'perm{b}'; res.append(rr)
    print(b, f'{time.time() - t0:.0f}s', {k: round(v, 1) if isinstance(v, float) else v for k, v in rr.items()}, flush=True)
    pd.DataFrame(res).to_csv(f'{out}/perm_null.csv', index=False)
d = pd.DataFrame(res); pm = d[d.kind != 'real']
k = int((pm.dBIC >= real['dBIC']).sum())
summ = dict(n_ccd=int(n), n_transits=int(len(ut)), transit_size_classes={int(s_): int((size == s_).sum()) for s_ in np.unique(size)},
            N=int(len(pm)), real=real, perm_dBIC_max=float(pm.dBIC.max()), perm_dBIC_p50=float(pm.dBIC.median()),
            perm_dBIC_p99=float(pm.dBIC.quantile(0.99)), perm_d5_max=float(pm.d5.max()), k_ge_real=k, p=(1 + k) / (len(pm) + 1),
            perm_P_median=float(pm.P.median()))
json.dump(summ, open(f'{out}/perm_null.json', 'w'), indent=1); print(json.dumps(summ, indent=1))
