"""Independent orbit refit from Gaia DR4 EPOCH_ASTROMETRY (see out/epoch_B/rule.txt).
usage: python -I epoch_refit.py <xml> <outdir> <source_id>
"""
import sys, json, numpy as np, pandas as pd
from astropy.io.votable import parse_single_table

xml, out, sid = sys.argv[1], sys.argv[2], int(sys.argv[3])
JIT = 0.097
YR = 365.25 * 86400e9
tab = parse_single_table(xml).to_table()
assert all(int(x) == sid for x in tab['source_id'])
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
P7 = np.c_[base, S * t * t / 2, C * t * t / 2]; P9 = np.c_[P7, S * t ** 3 / 6, C * t ** 3 / 6]

def wls(A, y, Wt):
    N = A.T @ (A * Wt[:, None]); p = np.linalg.solve(N, A.T @ (Wt * y)); r = y - A @ p
    return p, float(np.sum(Wt * r * r)), r

# one 5-sigma clip on the 5p fit
p, chi, r = wls(base, w, W); keep = np.abs(r) * np.sqrt(W) < 5 * np.sqrt(chi / (len(w) - 6))
c = c[keep].reset_index(drop=True); S, C, t, f, cf, w, W = S[keep], C[keep], t[keep], f[keep], cf[keep], w[keep], W[keep]
base, P7, P9 = base[keep], P7[keep], P9[keep]
tr = c.tr.values; n = len(w)
span_d = (t.max() - t.min()) * 365.25

def kep(M, e):
    E = M + e * np.sin(M)
    for _ in range(40): E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    return E
def orbit_design(P_d, e, phi, tt=None, SS=None, CC=None):
    tt = t if tt is None else tt; SS = S if SS is None else SS; CC = C if CC is None else CC
    M = 2 * np.pi * (tt * 365.25 / P_d - phi); E = kep(np.mod(M, 2 * np.pi), e)
    x = np.cos(E) - e; y = np.sqrt(1 - e * e) * np.sin(E)
    # X(east)=B x + G y ; Y(north)=A x + F y  -> columns for (A, B, F, G)
    return np.c_[CC * x, SS * x, CC * y, SS * y]
def ti_to_campbell(A, B, F, G):
    u = (A * A + B * B + F * F + G * G) / 2; v = A * G - B * F
    a = np.sqrt(u + np.sqrt((u + v) * (u - v)))
    wpO = np.arctan2(B - F, A + G); wmO = np.arctan2(-B - F, A - G)
    om = (wpO + wmO) / 2; Om = (wpO - wmO) / 2
    i = 2 * np.arctan(np.sqrt(np.abs((A - G) * np.cos(wpO) / ((A + G) * np.cos(wmO)))))
    return a, np.degrees(i), np.degrees(om) % 360, np.degrees(Om) % 180

res = {'source_id': sid, 'n_ccd': int(n), 'n_transits': int(len(np.unique(tr))), 'span_d': span_d, 'jitter_mas': JIT}
for name, A in [('5p', base), ('7p', P7), ('9p', P9)]:
    p, chi, _ = wls(A, w, W); res[f'chi2_{name}'] = chi; res[f'k_{name}'] = A.shape[1]

def grid(sel=None, Pgrid=None, egrid=None, ngrid=72):
    sel = np.ones(n, bool) if sel is None else sel
    best = (np.inf, None)
    Pgrid = np.exp(np.linspace(np.log(100), np.log(8000), 400)) if Pgrid is None else Pgrid
    egrid = np.arange(0, 0.93, 0.03) if egrid is None else egrid
    prof = []
    for P_d in Pgrid:
        bP = np.inf
        for e in egrid:
            for phi in np.arange(ngrid) / ngrid:
                A = np.c_[base[sel], orbit_design(P_d, e, phi)[sel]]
                try: p, chi, _ = wls(A, w[sel], W[sel])
                except np.linalg.LinAlgError: continue
                if chi < bP: bP = chi
                if chi < best[0]: best = (chi, (P_d, e, phi, p))
        prof.append((P_d, bP))
    return best, np.array(prof)

def refine(P0, e0, phi0, sel=None):
    from scipy.optimize import minimize
    sel = np.ones(n, bool) if sel is None else sel
    def fn(q):
        P_d, e, phi = q
        if not (0 <= e < 0.95 and 50 < P_d < 20000): return 1e12
        A = np.c_[base[sel], orbit_design(P_d, e, phi)[sel]]
        return wls(A, w[sel], W[sel])[1]
    m = minimize(fn, [P0, e0, phi0], method='Nelder-Mead', options=dict(xatol=1e-6, fatol=1e-6, maxiter=4000))
    P_d, e, phi = m.x; A = np.c_[base[sel], orbit_design(P_d, e, phi)[sel]]; p, chi, r = wls(A, w[sel], W[sel])
    return P_d, e, phi, p, chi

(chi0, (Pb, eb, phib, _)), prof = grid()
Pb, eb, phib, pb, chib = refine(Pb, eb, phib)
a0, inc, om, Om = ti_to_campbell(*pb[6:10])
res.update(chi2_orbit=chib, k_orbit=13, P_d=Pb, e=eb, phase=phib, a0_mas=a0, i_deg=inc, omega_deg=om, Omega_deg=Om,
           plx=pb[2], pmra=pb[3], pmdec=pb[4])
np.savetxt(f'{out}/P_profile.txt', prof, header='P_d chi2_min')
lnN = np.log(n)
res['dBIC_9p_minus_orbit'] = (res['chi2_9p'] + 10 * lnN) - (chib + 13 * lnN)
res['dchi2_5p_minus_orbit'] = res['chi2_5p'] - chib
res['red_chi2_orbit'] = chib / (n - 13)

# bootstrap by transit (refine only, from best)
rng = np.random.default_rng(1); ut = np.unique(tr); boots = []
for b in range(200):
    pick = rng.choice(ut, len(ut), replace=True); idx = np.concatenate([np.where(tr == u)[0] for u in pick])
    sel_w = np.zeros(n); np.add.at(sel_w, idx, 1)
    Wsave = W.copy(); W[:] = Wsave * sel_w
    try:
        P_d, e, phi, p, chi = refine(Pb, eb, phib, sel=sel_w > 0)
        boots.append((P_d, e, ti_to_campbell(*p[6:10])[0]))
    except Exception: pass
    W[:] = Wsave
boots = np.array(boots)
res['boot_n'] = len(boots); res['P_sd'] = float(np.std(boots[:, 0])); res['e_sd'] = float(np.std(boots[:, 1])); res['a0_sd'] = float(np.std(boots[:, 2]))

# 5-fold CV by transit
fold = {u: k % 5 for k, u in enumerate(rng.permutation(ut))}; fid = np.array([fold[u] for u in tr])
cv = {}
for name in ['5p', '9p', 'orbit']:
    ss = 0.0; ww = 0.0
    for k in range(5):
        tr_, te = fid != k, fid == k
        if name == 'orbit':
            P_d, e, phi, p, _ = refine(Pb, eb, phib, sel=tr_)
            A = np.c_[base, orbit_design(P_d, e, phi)]
        else:
            A = base if name == '5p' else P9
            p = wls(A[tr_], w[tr_], W[tr_])[0]
        r = w[te] - A[te] @ p; ss += np.sum(W[te] * r * r); ww += np.sum(W[te])
    cv[name] = float(np.sqrt(ss / ww))
res['cv_rms_mas'] = cv; res['cv_ratio_9p_over_orbit'] = cv['9p'] / cv['orbit']

# odd/even transit halves (grid restricted to 500-5000 d, then refine)
order = {u: k for k, u in enumerate(np.sort(ut))}; par = np.array([order[u] % 2 for u in tr])
halves = {}
for h in (0, 1):
    sel = par == h
    (_, (P0, e0, phi0, _)), _ = grid(sel, Pgrid=np.exp(np.linspace(np.log(500), np.log(5000), 120)), egrid=np.arange(0, 0.93, 0.05), ngrid=48)
    P_d, e, phi, p, chi = refine(P0, e0, phi0, sel=sel)
    halves['odd' if h else 'even'] = dict(P_d=P_d, e=e, a0=ti_to_campbell(*p[6:10])[0])
res['halves'] = halves

# chi2 at the DR4 orbit (P, e fixed; phase scanned for the Tp reference convention)
DR4 = dict(P=1411.577, Pe=12.90, e=0.4501, ee=0.0447, a0=2.1467, a0e=0.0849, i=118.10, om=118.40, Om=14.66, tp=524.535)
best_ph = min(((wls(np.c_[base, orbit_design(DR4['P'], DR4['e'], ph)], w, W)[1], ph) for ph in np.arange(720) / 720))
res['chi2_at_DR4_P_e_best_phase'] = best_ph[0]
for ref_yr in (2016.0, 2017.5):
    ph = ((ref_yr - 2017.5) * 365.25 + DR4['tp']) / DR4['P']
    res[f'chi2_at_DR4_P_e_tp_ref{ref_yr}'] = wls(np.c_[base, orbit_design(DR4['P'], DR4['e'], ph % 1)], w, W)[1]
res['DR4'] = DR4
for k, sd in [('P', 'P_sd'), ('e', 'e_sd'), ('a0', 'a0_sd')]:
    mine = res['P_d'] if k == 'P' else (res['e'] if k == 'e' else res['a0_mas'])
    res[f'z_{k}_vs_DR4'] = (mine - DR4[k]) / np.hypot(DR4[k + 'e'], res[sd])
json.dump(res, open(f'{out}/refit.json', 'w'), indent=1, default=float)
print(json.dumps(res, indent=1, default=float))
