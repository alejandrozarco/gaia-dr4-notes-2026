"""sim.py (lane n7dr3_20261221): shared pieces of the note-7 DR3-window test.
- catalogue rows (DR4 orbit row 01, DR4 gaia_source row 03, queried DR3 and DR2 rows);
- the DR4 correlation vector as a 12x12 matrix (column-major upper triangle, as the archive describes it);
- orbit draws: bare_deep orbit.py's draws() (independent normals) or the same with a correlated 7x7 block;
- the photocentre from bare_deep orbit.py (copied unchanged to code/bare_deep_copy/), Thiele-Innes and time conventions there
  (Dec = A X + F Y, RA* = B X + G Y; t_periastron relative to J2017.5);
- the equal-weight 5-parameter fit (reference epoch J2016.0) and the AEN proxy of t4_dr3sim.py;
- the rule's z and S/C/N verdict."""
import os, sys
import numpy as np, pandas as pd
CODE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, CODE); sys.path.insert(0, CODE + '/bare_deep_copy')
import orbit   # bare_deep orbit.py, unchanged copy
LANE = os.path.dirname(CODE); OUT, SRC = LANE + '/out', LANE + '/src'
JD16 = 2457389.0
DR3WIN = (2456863.9375, 2457901.86389); DR2WIN = (2456863.9375, 2457531.5)
ORB = ['period', 't_periastron', 'eccentricity', 'inclination', 'arg_periastron', 'pos_ascending_node', 'semi_major_axis']
AST = ['ra', 'dec', 'parallax', 'pmra', 'pmdec']


def rows():
    o = pd.read_csv(SRC + '/01_gaia_dr4_nss_two_body_orbit.csv').iloc[0]
    g = pd.read_csv(SRC + '/03_gaia_dr4_gaia_source.csv').iloc[0]
    d3 = pd.read_csv(OUT + '/dr3_gaia_source_row.csv').iloc[0]
    d2 = pd.read_csv(OUT + '/dr2_gaia_source_rows.csv').iloc[0]
    return o, g, d3, d2


def corr_matrix(vec_str, n=12):
    v = np.array([float(x) for x in vec_str.strip('()').split(',')])
    assert len(v) == n * (n - 1) // 2
    C = np.eye(n); k = 0
    for j in range(1, n):
        for i in range(j):
            C[i, j] = C[j, i] = v[k]; k += 1
    return C


def draws(o, plx_bias, n, rng, C7=None):
    """Like orbit.draws (same keys, same clipping and filtering). C7: 7x7 correlation of ORB (in ORB order) or None (independent)."""
    if C7 is None:
        return orbit.draws(o, plx_bias, n, rng)
    m = np.array([float(o[k]) for k in ORB]); s = np.array([float(o[k + '_error']) for k in ORB])
    X = rng.multivariate_normal(m, C7 * np.outer(s, s), n)
    plx = float(o['parallax']) + float(o['parallax_error']) * rng.standard_normal(n) - plx_bias
    d = dict(a0=X[:, 6], plx=plx, P=X[:, 0], e=np.clip(X[:, 2], 0, 0.98), inc=np.radians(X[:, 3]), om=np.radians(X[:, 4]),
             Om=np.radians(X[:, 5]), Tp=X[:, 1])
    ok = (d['a0'] > 0) & (d['plx'] > 0) & (d['P'] > 0)
    return {k: v[ok] for k, v in d.items()}


def design5(jd, th_deg, fal):
    s, c = np.sin(np.radians(th_deg)), np.cos(np.radians(th_deg)); tau = (jd - JD16) / 365.25
    return np.column_stack([s, c, s * tau, c * tau, fal]), s, c


def fit5(M, y):
    """equal weights; returns (params [ra*, dec, pmra, pmdec, plx], residuals, aen proxy)."""
    p, *_ = np.linalg.lstsq(M, y, rcond=None); r = y - M @ p; n = len(y)
    return p, r, float(np.sqrt(np.mean(r ** 2) * n / (n - 5)))


def al_signal(jd, s, c, d):
    """along-scan photocentre displacement (mas), shape (ndraw, ntr), for draws dict d (orbit.py keys)."""
    da, dd = orbit.photocentre(jd, d)
    return s[None, :] * da + c[None, :] * dd


def predict(jd, th, fal, d):
    M, s, c = design5(jd, th, fal); sig = al_signal(jd, s, c, d)
    out = np.empty((sig.shape[0], 4))
    for k in range(sig.shape[0]):
        p, r, aen = fit5(M, sig[k]); out[k] = (p[4], p[2], p[3], aen)
    return out   # columns: d_parallax, d_pmra, d_pmdec, aen_proxy


Q = [2.5, 5, 15.865, 50, 84.135, 95, 97.5]


def summarize(pred, obs, sig_obs, aen_obs):
    """pred (n,4); obs (3,) observed differences; sig_obs (3,) = sqrt(sigma_old^2 + sigma_DR4^2); aen_obs. Rule's z and verdict."""
    names = ['d_parallax', 'd_pmra', 'd_pmdec', 'aen']
    S = {}
    for j, nm in enumerate(names):
        q = np.percentile(pred[:, j], Q); S[nm] = dict(zip(['p2.5', 'p5', 'p16', 'p50', 'p84', 'p95', 'p97.5'], q))
    z, z0 = {}, {}
    for j, nm in enumerate(names[:3]):
        half = 0.5 * (S[nm]['p84'] - S[nm]['p16'])
        den = np.sqrt(sig_obs[j] ** 2 + half ** 2 + 0.05 ** 2)
        z[nm] = (obs[j] - S[nm]['p50']) / den
        z0[nm] = obs[j] / np.sqrt(sig_obs[j] ** 2 + 0.05 ** 2)
        S[nm]['den'] = den; S[nm]['obs'] = obs[j]
    a = S['aen']
    aen_in = (a['p2.5'] / 2 <= aen_obs <= a['p97.5'] * 2)
    cC = any(abs(v) > 5 for v in z.values()) or (a['p50'] >= 0.5 and aen_obs < 0.25 * a['p5'])
    cS = all(abs(v) <= 3 for v in z.values()) and aen_in
    verdict = 'C' if cC else ('S' if cS else 'N')
    why = (f'max|z| {max(abs(v) for v in z.values()):.2f}; AEN obs {aen_obs:.3f} in [{a["p2.5"] / 2:.3f}, {a["p97.5"] * 2:.3f}]: {aen_in}; '
           f'AEN-contradiction (pred p50 {a["p50"]:.3f} >= 0.5 and obs < 0.25 x p5 = {0.25 * a["p5"]:.3f}): {a["p50"] >= 0.5 and aen_obs < 0.25 * a["p5"]}')
    return dict(stats=S, z=z, z0=z0, chi2=float(sum(v ** 2 for v in z.values())), verdict=verdict, why=why, aen_obs=aen_obs)


def fmt(res, label):
    L = [f'--- {label}: verdict {res["verdict"]} ({res["why"]}); chi2 = sum z^2 = {res["chi2"]:.2f}']
    for nm in ['d_parallax', 'd_pmra', 'd_pmdec', 'aen']:
        s = res['stats'][nm]
        q = ' / '.join(f'{s[k]:.3f}' for k in ['p2.5', 'p16', 'p50', 'p84', 'p97.5'])
        if nm != 'aen':
            L.append(f'  {nm:10s} pred p2.5/16/50/84/97.5 {q} | obs {s["obs"]:.3f} | den {s["den"]:.3f} | z {res["z"][nm]:+.2f} | z0 {res["z0"][nm]:+.2f}')
        else:
            L.append(f'  {nm:10s} pred p2.5/16/50/84/97.5 {q} | p5 {s["p5"]:.3f} | obs {res["aen_obs"]:.3f}')
    return '\n'.join(L)
