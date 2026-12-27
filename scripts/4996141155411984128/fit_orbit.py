"""fit_orbit.py POSITIONS.csv [--gaia TRANSITS.csv] [--r12 FILE03] [--r56 FILE09] [--out RESULTS.json] [--omc]
Relative orbit of GJ 1001 C about B from the resolved positions, alone or together with the Gaia DR4 transits. numpy and scipy only.
The node is known only to a half turn; it is given between 0 and 180 deg.
Free: P, T, e, i, node, omega, a; a scale and a north term per camera (with priors); with Gaia also the mass fraction of C, its light
fraction in G (prior) and five linear astrometric terms (parallax with the prior of GJ 1001A).
Total mass = (a / parallax)^3 / P^2. Errors printed here are formal (from the curvature of chi2).
--r12, --r56: tables of the other reductions, for the spread of the mass and the test of the 4-yr orbit.
--omc writes the residuals of the main fit into the columns omc_sep and omc_pa of POSITIONS.csv."""
import sys, json, csv, argparse, numpy as np
from scipy.optimize import least_squares
from scipy.interpolate import RectBivariateSpline
PLX = (81.1945 + 0.06, 0.03)  # GJ 1001A: DR4 parallax minus DPAC's tentative bias (-0.0600); prior error (mas)
BIAS = -0.0447  # DPAC's tentative parallax bias for BC (mas), added when BC's own scans are fitted
BETA = (0.473, 0.005)  # light fraction of C in G and its error: inferred from HST filters, not measured
SCALE = np.array([0.003, 0.0004, 0.0005, 0.00185])  # prior errors of the scale: NICMOS, HRC, NACO S13, NACO S27 (fraction)
NORTH = np.array([0.3, 0.02, 0.1, 0.4])  # prior errors of the north (deg), same order
JP, JG = (0.02, 0.05)  # extra error added to positions and to Gaia transits (mas)
YR = 365.25

def rows(fn):
    return list(csv.DictReader((l for l in open(fn) if l[0] != '#')))
CAM = ['NICMOS', 'HRC', 'S13', 'S27']

def cam(r):
    return next((k for k, c in enumerate(CAM) if c in r['camera']))

def table(fn, s='sep_mas', p='pa_deg'):
    return np.array([[float(r['mjd']), float(r[s]), float(r['e_sep']), float(r[p]), float(r['e_pa']), cam(r)] for r in rows(fn) if r[s] != ''])

def gaia(fn):
    return np.array([[float(r[k]) for k in ('bmjd_tcb', 'scan_pa_deg', 'plx_factor', 'al_mas', 'e_al')] for r in rows(fn)])

def kepler(M, e):
    M = (M + np.pi) % (2 * np.pi) - np.pi
    E = M + 0.85 * e * np.sign(np.sin(M))
    for _ in range(60):
        d = (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
        E = E - d
        if np.max(abs(d)) < 1e-12:
            break
    return E

def orbit(el, t):
    """offset (east, north) of C from B; el = P, T, e, i, node, omega, a"""
    P, T, e, i, O, w, a = el
    E = kepler(2 * np.pi * (t - T) / P, e)
    X = a * (np.cos(E) - e)
    Y = a * np.sqrt(1 - e * e) * np.sin(E)
    c, s = (np.cos, np.sin)
    return ((s(O) * c(w) + c(O) * s(w) * c(i)) * X + (-s(O) * s(w) + c(O) * c(w) * c(i)) * Y, (c(O) * c(w) - s(O) * s(w) * c(i)) * X + (-c(O) * s(w) - s(O) * c(w) * c(i)) * Y)

def el(p):
    return (p[0], p[1], min(p[2] ** 2 + p[3] ** 2, 0.97), np.arccos(np.clip(p[4], -1, 1)), p[5], np.arctan2(p[3], p[2]), np.exp(min(p[6], 20.0)))
_B = None

def blend():
    """Shift of the Gaia single-star centroid from the light centre for a pair in one window, against along-scan separation (mas) and light
    fraction. Own model: 1.45 m aperture, 58.93 mas pixels, 22 mas blur, 12 pixels, maximum-likelihood fit. Not DPAC's calibration."""
    global _B
    if _B is not None:
        return _B
    PX = 58.93
    x = np.arange(-1500, 1501.0)
    o = 0
    k = np.arange(-400, 401.0)
    lam = (0.76, 0.82, 0.88, 0.94, 1.0)
    wt = np.array((0.25, 0.45, 0.6, 0.5, 0.25))
    wt /= wt.sum()
    for l, w in zip(lam, wt):
        o = o + w * np.sinc(1.45 * x / 206264806.247 / (l * 1e-06)) ** 2 / l
    b = (abs(k) < PX / 2) * 1.0
    g = np.exp(-k * k / 2 / 22.0 ** 2)
    o = np.convolve(np.convolve(o, b / b.sum(), 'same'), g / g.sum(), 'same')
    o /= o.sum()
    do = np.gradient(o, 1.0)
    S = np.arange(0, 131, 10.0)
    Bt = np.array([0.42, 0.45, 0.473, 0.5, 0.53])
    T = np.zeros((len(S), len(Bt)))
    n = (np.arange(12) - 5.5) * PX
    F, bg, rn = (3800.0, 6.0, 4.5)
    for a, s in enumerate(S):
        for j, be in enumerate(Bt):
            r = []
            for ph in np.arange(6) / 6 - 0.5:
                c = ph * PX
                d = F * PX * ((1 - be) * np.interp(n - (c - be * s), x, o) + be * np.interp(n - (c + (1 - be) * s), x, o)) + bg
                q = np.array([F, bg, c])
                for _ in range(80):
                    m = np.interp(n - q[2], x, o) * PX
                    J = np.c_[m, np.ones(12), -q[0] * PX * np.interp(n - q[2], x, do)]
                    M = q[0] * m + q[1]
                    W = 1 / (np.maximum(M, 0.5) + rn ** 2)
                    u = np.linalg.solve(J.T @ (J * W[:, None]), J.T @ (W * (d - M)))
                    u[2] = np.clip(u[2], -10, 10)
                    q = q + u
                    if abs(u[2]) < 1e-06:
                        break
                r.append(q[2] - c)
            T[a, j] = np.mean(r)
    _B = RectBivariateSpline(S, Bt, T, kx=3, ky=2)
    return _B

def linear(G):
    s, c = (np.sin(np.radians(G[:, 1])), np.cos(np.radians(G[:, 1])))
    ty = (G[:, 0] - 57935.0) / YR
    return (s, c, np.c_[s, c, ty * s, ty * c, G[:, 2]])

def single(G):
    s, c, L = linear(G)
    e = np.hypot(G[:, 4], JG)
    x = np.linalg.lstsq(L / e[:, None], G[:, 3] / e, rcond=None)[0]
    r = G[:, 3] - L @ x
    return (r, e, float(((r / e) ** 2).sum()))

def fit(V, G=None, lsf=True, starts=30, p0=None, P=(700, 760), half=False, floor=0.0, seed=0, scale=SCALE, shift=1.0):
    """V: position table. half: each angle may be read half a turn round. floor: least error (mas) of a position in each direction.
    shift: factor applied to the separations of NACO S13 (test of the pixel scale)."""
    c = V[:, 5].astype(int)
    sep = V[:, 1] * np.where(c == 2, shift, 1.0)
    er = np.maximum(np.hypot(V[:, 2], JP), floor)
    et = np.maximum(np.hypot(np.radians(V[:, 4]) * sep, JP), floor)
    if G is not None:
        s, co, L = linear(G)
        eg = np.hypot(G[:, 4], JG)
        A = np.vstack([L / eg[:, None], [0, 0, 0, 0, 1 / PLX[1]]])
        B = blend() if lsf else None
    h = 180.0 if half else 360.0

    def res(p, full=False):
        o = el(p)
        x, y = orbit(o, V[:, 0])
        th = np.degrees(np.arctan2(x, y)) - p[13:17][c]
        dr = sep - np.hypot(x, y) * (1 + p[9:13][c])
        da = (V[:, 3] - th + h / 2) % h - h / 2
        r = [dr / er, np.radians(da) * sep / et, p[9:13] / scale, p[13:17] / NORTH]
        gr = lin = None
        if G is not None:
            x, y = orbit(o, G[:, 0])
            q = x * s + y * co
            off = -(p[7] - p[8]) * q
            if lsf:
                off = off + np.sign(q) * B.ev(np.minimum(abs(q), 130), np.full(len(q), p[8]))
            b = np.r_[(G[:, 3] - off) / eg, (PLX[0] + BIAS) / PLX[1]]
            lin = np.linalg.lstsq(A, b, rcond=None)[0]
            gr = b - A @ lin
            r += [gr, [(p[8] - BETA[0]) / BETA[1]]]
        else:
            r += [[(p[7] - 0.5) / 0.05, (p[8] - BETA[0]) / BETA[1]]]
        r = np.concatenate(r)
        return (r, dr, da, gr, lin) if full else r
    rg = np.random.default_rng(seed)
    best = None
    xs = np.r_[1, 3, 0.03, 0.03, 0.05, 0.05, 0.02, 0.01, 0.005, scale, NORTH]
    for k in range(starts if p0 is None else 1):
        if p0 is None:
            e = rg.uniform(0, 0.85)
            w, O = rg.uniform(0, 2 * np.pi, 2)
            q = np.r_[rg.uniform(*P), 54000 + rg.uniform(0, P[1]), e ** 0.5 * np.cos(w), e ** 0.5 * np.sin(w), rg.uniform(-0.95, 0.95), O, np.log(rg.uniform(55, 110)), 0.5, BETA[0], np.zeros(8)]
        else:
            q = np.array(p0, float)
        try:
            r = least_squares(res, q, x_scale=xs, max_nfev=400)
        except Exception:
            continue
        if not P[0] * 0.9 < r.x[0] < P[1] * 1.1:
            continue
        if best is None or r.cost < best.cost:
            best = r
    x = best.x
    C = np.linalg.pinv(best.jac.T @ best.jac)
    C = (C + C.T) / 2
    f, dr, da, gr, lin = res(x, True)
    o = el(x)
    n = len(V)
    px = lin[4] - BIAS if G is not None else PLX[0]
    spx = np.linalg.inv(A.T @ A)[4, 4] ** 0.5 if G is not None else PLX[1]
    S = np.random.default_rng(5).multivariate_normal(x, C, 6000, method='svd')
    S = S[abs(S[:, 4]) < 1]
    pl = px + np.random.default_rng(6).normal(size=len(S)) * spx
    M = (o[6] / px) ** 3 / (o[0] / YR) ** 2
    MS = (np.exp(S[:, 6]) / pl) ** 3 / (S[:, 0] / YR) ** 2
    e = S[:, 2] ** 2 + S[:, 3] ** 2
    return dict(x=x, S=S, M=M, sM=MS.std(), P=x[0], sP=C[0, 0] ** 0.5, T=x[1], sT=C[1, 1] ** 0.5, e=o[2], se=e.std(), i=np.degrees(o[3]), si=np.degrees(np.arccos(S[:, 4])).std(), node=np.degrees(o[4]) % 180, omega=(np.degrees(o[5]) + 180 * (np.degrees(o[4]) % 360 >= 180)) % 360, a=o[6], sa=o[6] * C[6, 6] ** 0.5, plx=px, splx=spx, qC=x[7], sqC=C[7, 7] ** 0.5, chi2_pos=float((f[:2 * n] ** 2).sum()), n_pos=2 * n, chi2_gaia=float((gr[:-1] ** 2).sum()) if G is not None else None, scale=x[9:13], north=x[13:17], dr=dr, da=da, gres=None if G is None else gr[:-1] * eg)

def gaia_only(G, Ps=(560, 900), start=(680, 780), n=60):
    """Gaia transits alone, light centre: free Kepler orbit (linear Thiele-Innes constants), eccentricity up to 0.97. The errors mean nothing
    where the best fit lies at a limit of P or e."""
    s, c, L = linear(G)
    eg = np.hypot(G[:, 4], JG)
    pr = np.r_[np.zeros(4), 1 / PLX[1], np.zeros(4)]

    def lin(p):
        e = min(p[2] ** 2 + p[3] ** 2, 0.97)
        E = kepler(2 * np.pi * (G[:, 0] - p[1]) / p[0], e)
        X = np.cos(E) - e
        Y = np.sqrt(1 - e * e) * np.sin(E)
        A = np.vstack([np.c_[L, X * s, X * c, Y * s, Y * c] / eg[:, None], pr])
        b = np.r_[G[:, 3] / eg, (PLX[0] + BIAS) / PLX[1]]
        x = np.linalg.lstsq(A, b, rcond=None)[0]
        return (b - A @ x, x)
    best = None
    rg = np.random.default_rng(1)
    for k in range(n):
        e = rg.uniform(0, 0.8) ** 0.5
        u = rg.uniform(0, 6.28)
        q = [rg.uniform(*start), 57900 + rg.uniform(0, start[1]), e * np.cos(u), e * np.sin(u)]
        r = least_squares(lambda p: lin(p)[0], q, x_scale=[5, 20, 0.1, 0.1], bounds=([Ps[0], 0, -0.97, -0.97], [Ps[1], 100000.0, 0.97, 0.97]))
        if best is None or r.cost < best.cost:
            best = r
    J = best.jac
    C = np.linalg.pinv(J.T @ J)
    p = best.x
    e = min(p[2] ** 2 + p[3] ** 2, 0.97)
    S = np.random.default_rng(2).multivariate_normal(p, C, 4000, method='svd', check_valid='ignore')
    r, x = lin(p)
    B_, A_, G_, F_ = x[5:9]
    u = (A_ ** 2 + B_ ** 2 + F_ ** 2 + G_ ** 2) / 2
    v = A_ * G_ - B_ * F_
    a0 = np.sqrt(u + np.sqrt(u * u - v * v))
    return dict(P=p[0], sP=C[0, 0] ** 0.5, e=e, se=float(np.sqrt(4 * (p[2] ** 2 * C[2, 2] + p[3] ** 2 * C[3, 3] + 2 * p[2] * p[3] * C[2, 3]))), a0=a0, i=float(np.degrees(np.arccos(v / a0 ** 2))), chi2=float((r[:-1] ** 2).sum()))

def carry(V, G):
    """orbit from the images alone, held fixed, tried on the Gaia transits with one free amplitude; also with the phase moved"""
    d = fit(V, starts=30)
    s, c, L = linear(G)
    eg = np.hypot(G[:, 4], JG)
    out = []
    o = list(el(d['x']))
    for ph in np.r_[0, np.arange(1, 200) / 200]:
        q = o.copy()
        q[1] += ph * q[0]
        x, y = orbit(q, G[:, 0])
        A = np.vstack([np.c_[L, x * s + y * c] / eg[:, None], [0, 0, 0, 0, 1 / PLX[1], 0]])
        b = np.r_[G[:, 3] / eg, (PLX[0] + BIAS) / PLX[1]]
        r = b - A @ np.linalg.lstsq(A, b, rcond=None)[0]
        out.append(float((r[:-1] ** 2).sum()))
    A = np.vstack([L / eg[:, None], [0, 0, 0, 0, 1 / PLX[1]]])
    r = b - A @ np.linalg.lstsq(A, b, rcond=None)[0]
    return dict(chi2_single_A_parallax=float((r[:-1] ** 2).sum()), chi2_carried=out[0], n_phases_tried=199, good_phases=[round(k / 200, 3) for k in range(1, 200) if out[k] <= out[0]], worst=max(out))

def predict(d):
    from datetime import date, timedelta
    D = lambda m: (date(1858, 11, 17) + timedelta(days=float(m))).isoformat()
    mj = lambda s: (date.fromisoformat(s) - date(1858, 11, 17)).days
    x = d['x']
    S = d['S'][:2000]
    n = round((61830 - x[1]) / x[0])
    tp = x[1] + n * x[0]
    stp = (S[:, 1] + n * S[:, 0]).std()
    t = np.arange(tp - 150, tp + 150, 0.25)

    def dv(q):
        P, T, e, i, O, w, a = el(q)
        E = kepler(2 * np.pi * (t - T) / P, e)
        nu = 2 * np.arctan2(np.sqrt(1 + e) * np.sin(E / 2), np.sqrt(1 - e) * np.cos(E / 2))
        return abs(a / d['plx'] * 29.7847 * np.sin(i) / (P / YR) / np.sqrt(1 - e * e) * (np.cos(w + nu) + e * np.cos(w)))
    r = np.hypot(*orbit(el(x), t))
    v = dv(x)
    tab = []
    for day in ('2027-01-01', '2027-04-01', '2027-07-01', '2027-10-01', '2028-01-01', '2028-02-01', '2028-03-01', '2028-04-01', '2028-05-01', '2028-07-01', '2028-10-01', '2029-01-01'):
        m = np.array([float(mj(day))])
        X, Y = orbit(el(x), m)
        Z = np.array([orbit(el(q), m) for q in S[:1000]])[:, :, 0]
        pa = float(np.degrees(np.arctan2(X, Y))[0]) % 360
        dp = (np.degrees(np.arctan2(Z[:, 0], Z[:, 1])) - pa + 180) % 360 - 180
        tab.append(dict(date=day, sep_mas=round(float(np.hypot(X, Y)[0]), 1), e_sep=round(max(1.0, float(np.hypot(*Z.T).std())), 1), pa_deg=round(pa, 1), e_pa=round(max(2.0, float(dp.std())), 1)))
    return dict(periastron=D(tp), e_periastron_d=float(stp), closest_mas=float(r.min()), closest_date=D(t[r.argmin()]), dv_max=float(v.max()), dv_date=D(t[v.argmax()]), dv_err=float(np.std([dv(q).max() for q in S[:300]])), table=tab)

def gap(d, V, G):
    """the longest part of the orbit without an image, and the Gaia transits in it"""
    P, T = (d['P'], d['T'])
    f = np.sort((V[:, 0] - T) / P % 1)
    g = np.diff(np.r_[f, f[0] + 1])
    k = g.argmax()
    a, b = (f[k], f[k] + g[k])
    q = ((G[:, 0] - T) / P - a) % 1
    m = q < b - a
    dt = ((G[:, 0] - T) / P + 0.5) % 1 * P - 0.5 * P
    u = np.sort(dt[m])
    from datetime import date, timedelta
    n = np.floor((G[m, 0] - T) / P + 0.5).astype(int)
    Q = {}
    for e in np.unique(n):
        Q[(date(1858, 11, 17) + timedelta(days=float(T + e * P))).isoformat()] = np.sort(np.round(dt[m][n == e], 1)).tolist()
    return dict(days=float((b - a) * P), fraction_of_period=float(b - a), from_periastron_d=[float((a - 1) * P), float((b - 1) * P)], n_gaia_in_gap=int(m.sum()), n_gaia=len(G), days_from_periastron_of=Q)

def show(n, d):
    print('%-44s P %.2f+-%.2f e %.4f+-%.4f i %.1f+-%.1f node %.1f omega %.1f a %.2f+-%.2f plx %.3f M %.4f+-%.4f chi2 %.1f/%d%s' % (n, d['P'], d['sP'], d['e'], d['se'], d['i'], d['si'], d['node'], d['omega'], d['a'], d['sa'], d['plx'], d['M'], d['sM'], d['chi2_pos'], d['n_pos'], '' if d['chi2_gaia'] is None else ' gaia %.1f qC %.3f+-%.3f' % (d['chi2_gaia'], d['qC'], d['sqC'])), flush=True)

if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('positions')
    ap.add_argument('--gaia')
    ap.add_argument('--r12')
    ap.add_argument('--r56')
    ap.add_argument('--out')
    ap.add_argument('--omc', action='store_true')
    a = ap.parse_args()
    V = table(a.positions)
    R = {}

    def keep(n, d, **k):
        R[n] = {q: float(v) if np.isscalar(v) and v is not None else v for q, v in d.items() if q not in ('x', 'S', 'dr', 'da', 'gres')}
        R[n].update(k)
        R[n] = {q: v.tolist() if hasattr(v, 'tolist') else v for q, v in R[n].items()}
        show(n, d)
    keep('images only', fit(V))
    G = gaia(a.gaia) if a.gaia else None
    if G is not None:
        r, e, c1 = single(G)
        R['gaia single star'] = dict(chi2=c1, n=len(G), rms=float(r.std()))
        print('gaia single star chi2 %.1f for %d transits' % (c1, len(G)))
    main = fit(V, G)
    keep('main', main, rms_gaia=None if G is None else float(main['gres'].std()))
    p0 = main['x']
    print('scale, north terms', np.round(main['scale'], 4), np.round(main['north'], 3))
    if G is not None:
        keep('plain light centre', fit(V, G, lsf=False))
        g = gaia_only(G)
        R['gaia alone'] = g
        print('gaia alone', {k: round(float(v), 3) for k, v in g.items()})
        g = gaia_only(G, (1270, 1725), (1280, 1720), 300)
        R['gaia alone, 1270 to 1725 d'] = g
        print('gaia alone, 1270 to 1725 d', {k: round(float(v), 3) for k, v in g.items()})
        c = carry(V, G)
        R['images carried to gaia'] = c
        print('carried', c)
        c = gap(main, V, G)
        R['part of the orbit without images'] = c
        print('gap', c)
    keep('without 2013', fit(V[V[:, 0] < 55000], G))
    keep('without 2008 June', fit(V[abs(V[:, 0] - 54627.4) > 1], G))
    keep('NACO S13 only', fit(V[V[:, 5] == 2], G))
    keep('0.5 mas floor', fit(V, G, floor=0.5))
    keep('1 mas floor', fit(V, G, floor=1.0))
    keep('S13 scale 0.05 % larger', fit(V, G, shift=1.0005, scale=np.array([0.003, 0.0004, 1e-05, 0.00185])))
    keep('S13 scale held', fit(V, G, scale=np.array([0.003, 0.0004, 1e-05, 0.00185])))
    keep('S13 scale nearly free (error 1 %)', fit(V, G, scale=np.array([0.003, 0.0004, 0.01, 0.00185])))
    V3 = table(a.positions, 'sep_r3', 'pa_r3')
    keep('reduction 3', fit(V3, G))
    V4 = table(a.positions, 'sep_r4', 'pa_r4')
    keep('reduction 4 (10 nights)', fit(V4, G))
    k = np.isin(V3[:, 0], V4[:, 0])
    keep('reduction 3, same 10 nights', fit(V3[k], G))
    T = {3: V3, 4: V4}
    if a.r12:
        for n in (1, 2):
            W = np.array([[float(r[q]) for q in ('mjd', 'sep_mas', 'e_sep', 'pa_deg', 'e_pa')] + [0] for r in rows(a.r12) if r['reduction'] == str(n)])
            W[:, 5] = np.where(W[:, 0] < 52600, 0, np.where(W[:, 0] < 53000, 1, np.where(W[:, 0] < 53270, 0, 2)))
            T[n] = W
            keep('reduction %d' % n, fit(W, G))
    if a.r56:
        for n in (5, 6):
            T[n] = np.array([[float(r[q]) for q in ('mjd', 'sep_mas', 'e_sep', 'pa_deg', 'e_pa')] + [1 if r['camera'] == 'HST ACS/HRC' else 2] for r in rows(a.r56) if r['reduction'] == str(n)])
        hrc = V[V[:, 5] == 1]
        T[6] = np.vstack([hrc, T[6]])
        for n in (5, 6):
            keep('reduction %d' % n, fit(T[n], G))
    if a.r12 and a.r56:
        name = {4: 'reduction 4 (10 nights)'}
        m = [R[name.get(n, 'reduction %d' % n)]['M'] for n in (1, 2, 3, 4, 5, 6)]
        for k in (4, 5, 6):
            R['spread, reductions 1 to %d' % k] = dict(masses=m[:k], mean=float(np.mean(m[:k])), sd=float(np.std(m[:k], ddof=1)))
            print('reductions 1 to %d: mean %.4f sd %.4f' % (k, np.mean(m[:k]), np.std(m[:k], ddof=1)))
        near = lambda X, d: X[abs(X[:, 0] - d) < 1]
        days = [d for d in V[V[:, 5] > 0][:, 0] if d < 55000 and all((len(near(T[n], d)) for n in T))]
        m = []
        for n in (1, 2, 3, 4, 5, 6):
            Q = np.vstack([near(T[n], d)[:1] for d in days])
            Q[:, 2] = 0.4
            Q[:, 4] = np.degrees(0.4 / Q[:, 1])
            d = fit(Q, G)
            keep('reduction %d, common dates, 0.4 mas' % n, d)
            m.append(d['M'])
        for k in (4, 5, 6):
            R['spread on %d common dates, reductions 1 to %d' % (len(days), k)] = dict(masses=m[:k], mean=float(np.mean(m[:k])), sd=float(np.std(m[:k], ddof=1)))
            print('%d common dates, reductions 1 to %d: mean %.4f sd %.4f' % (len(days), k, np.mean(m[:k]), np.std(m[:k], ddof=1)))
    m1 = V[:, 0] < 53700
    m2 = V[:, 0] < 53916
    for lab, m in (('to 2005 Nov (6 epochs)', m1), ('to 2006 Jun (8 epochs)', m2), ('to 2006 Jun without 2005 Dec (7 epochs)', m2 & (abs(V[:, 0] - 53709) > 1)), ('all', V[:, 0] > 0)):
        for P in ((690, 770), (1250, 1700)):
            keep('half turns allowed, %s, near %d yr' % (lab, round(np.mean(P) / YR)), fit(V[m], P=P, half=True, floor=1.0, starts=120))
    keep('no half turns, to 2005 Nov (6 epochs), near 4 yr', fit(V[m1], P=(1250, 1700), floor=1.0, starts=120))
    keep('no half turns, to 2005 Nov (6 epochs), near 2 yr', fit(V[m1], P=(690, 770), floor=1.0, starts=120))
    sets = [('adopted table', V[np.isin(V[:, 5], (1, 2))])] + ([('reduction 5', T[5]), ('reduction 6', T[6])] if a.r56 else [])
    for lab, X in sets:
        d = X[:, 0]
        j6, l6, j8 = (abs(d - 53915.4) < 1, abs(d - 53935.4) < 1, abs(d - 54627.4) < 1)
        for w, m in (('all 13', d > 0), ('without 2006 Jun and 2008 Jun', ~j6 & ~j8), ('without 2006 Jun, 2006 Jul and 2008 Jun', ~j6 & ~l6 & ~j8)):
            for P in ((690, 770), (1250, 1700)):
                keep('half turns allowed, HST ACS and NACO S13, %s, %s, near %d yr' % (lab, w, round(np.mean(P) / YR)), fit(X[m], P=P, half=True, floor=1.0, starts=120))
    q = predict(main)
    R['predictions'] = q
    print({k: v for k, v in q.items() if k != 'table'})
    [print(z) for z in q['table']]
    if a.omc:
        L = open(a.positions).read().split('\n')
        h = next((k for k, l in enumerate(L) if l.startswith('date_ut')))
        c = L[h].split(',')
        i, j = (c.index('omc_sep'), c.index('omc_pa'))
        for k in range(len(V)):
            z = L[h + 1 + k].split(',', len(c) - 1)
            z[i], z[j] = ('%.2f' % main['dr'][k], '%.2f' % main['da'][k])
            L[h + 1 + k] = ','.join(z)
        open(a.positions, 'w').write('\n'.join(L))
    if a.out:
        json.dump(R, open(a.out, 'w'), indent=1)
