"""Step 2b/3 (prereg out/prereg.txt): direct 3-body integration (star + planet + DR4 companion), vectorised over inner-orbit orientations.
For each outer-orbit draw: 2 branches (sign of n_in.s) x 180 node angles phi (2 deg). Fixed-step RK4 (step P_in/NSTEP), barycentric,
units AU, day, Msun. Output per transit epoch: mid-time (planet-star sky separation minimum, planet in front) + light-travel time of the
inner barycentre, and impact parameter b = sky separation / R*. Also the analytic secular db/dt and mutual inclination per config.
usage: s2_nbody.py WORK OUTNPZ DRAW_START DRAW_END [NSTEP] [b_ref]   (draw 0 = nominal DR4 elements)"""
import os
for v in ['OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS']: os.environ[v] = '1'
import sys, json, time
import numpy as np

W, OUTF = sys.argv[1], sys.argv[2]
D0, D1 = int(sys.argv[3]), int(sys.argv[4])
NSTEP = int(sys.argv[5]) if len(sys.argv) > 5 else 600
BREF = float(sys.argv[6]) if len(sys.argv) > 6 else None
G = 2.959122082855911e-4            # AU^3 / (Msun d^2)
AUD = 499.004783836 / 86400.         # light time per AU [d]
MJ = 9.547919e-4
RJ = json.load(open(f'{W}/data/F00283.json'))
Rr = RJ['real']; P_L = Rr['P']; T0_L = Rr['T0']; aR = Rr['template']['aR']
EP_REF = 12; T_REF = T0_L + EP_REF * P_L
T_START, T_END = 1290.0, 4060.0

# fixed DR4 inputs (prereg)
NOM = dict(P=636.4503287592173, e=0.2705441472366552, w=268.9487241580223, O=56.236087612170756, i=125.67199711778825,
           tp=76.45015390012611, M1=1.4063449, M2=0.2266036)
ERR = dict(P=1.7330489, e=0.029091226, w=5.649703, O=1.5656904, i=1.4591324, tp=9.7651825, M1=0.5 * (1.4812099 - 1.330392),
           M2=0.5 * (0.26757422 - 0.18790253))
REF_EPOCH_BTJD = 936.875
RVS = dict(P=633.7497214316363, K=3.4131374, e=0.22050032339297987, w=78.87678462588599, tp=60.02336208846805)


def kepler_E(M, e):
    E = M + e * np.sin(M)
    for _ in range(50):
        E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    return E


def orbit_state(t, P, e, w, O, inc, tp_btjd, a):
    """position/velocity (E, N, Z_away) of a body on an orbit with Campbell elements (deg); right-handed (E, N, away)."""
    n = 2 * np.pi / P; M = n * (t - tp_btjd); E = kepler_E(np.mod(M, 2 * np.pi), e)
    X = np.cos(E) - e; Y = np.sqrt(1 - e * e) * np.sin(E)
    Ed = n / (1 - e * np.cos(E)); Xd = -np.sin(E) * Ed; Yd = np.sqrt(1 - e * e) * np.cos(E) * Ed
    w_, O_, i_ = np.radians([w, O, inc])
    A = np.cos(w_) * np.cos(O_) - np.sin(w_) * np.sin(O_) * np.cos(i_)
    B = np.cos(w_) * np.sin(O_) + np.sin(w_) * np.cos(O_) * np.cos(i_)
    F = -np.sin(w_) * np.cos(O_) - np.cos(w_) * np.sin(O_) * np.cos(i_)
    Gt = -np.sin(w_) * np.sin(O_) + np.cos(w_) * np.cos(O_) * np.cos(i_)
    Cz = np.sin(w_) * np.sin(i_); Hz = np.cos(w_) * np.sin(i_)
    r = a * np.array([B * X + Gt * Y, A * X + F * Y, Cz * X + Hz * Y])
    v = a * np.array([B * Xd + Gt * Yd, A * Xd + F * Yd, Cz * Xd + Hz * Yd])
    return r, v


def rv_sign_check(el):
    """returns +1 if the astrometric (w, O) gives the RVS velocity sign for the primary, else -1 (then use w+180, O+180)."""
    tt = np.linspace(0, el['P'], 400) + 1000.
    _, v = orbit_state(tt, el['P'], el['e'], el['w'], el['O'], el['i'], REF_EPOCH_BTJD + el['tp'], 1.0)
    vz = v[2]
    nu = 2 * np.arctan2(np.sqrt(1 + RVS['e']) * np.sin(kepler_E(np.mod(2 * np.pi / RVS['P'] * (tt - REF_EPOCH_BTJD - RVS['tp']), 2 * np.pi), RVS['e']) / 2),
                        np.sqrt(1 - RVS['e']) * np.cos(kepler_E(np.mod(2 * np.pi / RVS['P'] * (tt - REF_EPOCH_BTJD - RVS['tp']), 2 * np.pi), RVS['e']) / 2))
    vr = np.cos(np.radians(RVS['w']) + nu) + RVS['e'] * np.cos(np.radians(RVS['w']))
    c = np.corrcoef(vz, vr)[0, 1]
    return (1 if c > 0 else -1), c


def run(el, phis, branches, bref, nstep):
    """integrate all configs; return dict of arrays."""
    M1, M2, mp = el['M1'], el['M2'], 1.0 * MJ
    Min = M1 + mp; Mt = Min + M2
    s_, c_ = rv_sign_check(el)
    w_use, O_use = (el['w'], el['O']) if s_ > 0 else (el['w'] + 180., el['O'] + 180.)
    a_rel = (G * Mt * el['P'] ** 2 / (4 * np.pi ** 2)) ** (1 / 3.)
    # primary (inner barycentre) orbit has elements (w_use, O_use); companion relative orbit = -(that) scaled
    r1, v1 = orbit_state(np.array([T_REF]), el['P'], el['e'], w_use, O_use, el['i'], REF_EPOCH_BTJD + el['tp'], a_rel * M2 / Mt)
    r1 = r1[:, 0]; v1 = v1[:, 0]
    r2 = -r1 * Min / M2; v2 = -v1 * Min / M2
    # outer normal (relative orbit companion - inner bary)
    nout = np.cross(r2 - r1, v2 - v1); nout /= np.linalg.norm(nout)
    nc = len(phis)
    cth = bref / aR * branches; sth = np.sqrt(1 - cth ** 2)
    nin = np.stack([sth * np.cos(phis), sth * np.sin(phis), cth], 1)
    s = np.array([0, 0, 1.])
    u1 = -s[None, :] + cth[:, None] * nin; u1 /= np.linalg.norm(u1, axis=1)[:, None]
    u2 = np.cross(nin, u1)
    P_in = el.get('P_in', P_L)
    a_in = (G * Min * P_in ** 2 / (4 * np.pi ** 2)) ** (1 / 3.)
    Rstar = (G * M1 * P_L ** 2 / (4 * np.pi ** 2)) ** (1 / 3.) / aR
    vin = np.sqrt(G * Min / a_in)
    # start at conjunction at T_REF minus a light-time-free phase: place planet at u1 (in front)
    al = 2 * np.pi * 0.3 / P_in                     # start 0.3 d before conjunction (so the T_REF transit is detected)
    rrel = a_in * (np.cos(al) * u1 - np.sin(al) * u2); vrel = vin * (np.sin(al) * u1 + np.cos(al) * u2)
    # body positions: 0 star, 1 planet, 2 companion
    X = np.zeros((nc, 3, 3)); V = np.zeros((nc, 3, 3))
    X[:, 0] = r1 - mp / Min * rrel; X[:, 1] = r1 + M1 / Min * rrel; X[:, 2] = r2
    V[:, 0] = v1 - mp / Min * vrel; V[:, 1] = v1 + M1 / Min * vrel; V[:, 2] = v2
    m = np.array([M1, mp, M2])
    cosim = nin @ nout
    # analytic secular db/dt (quadrupole, test-particle inner orbit)
    n_out = 2 * np.pi / el['P']; n_in = 2 * np.pi / P_L
    Kp = 0.75 * n_out ** 2 / n_in * M2 / Mt * (1 - el['e'] ** 2) ** -1.5            # rad/day
    cr = np.cross(np.broadcast_to(nout, nin.shape), nin) @ s
    dbdt_an = aR * np.sign(cth) * (-Kp * cosim * cr) * 365.25
    AL1 = P_L ** 2 / (2 * np.pi * el['P']) * M2 / Mt * (1 - el['e'] ** 2) ** -1.5 * 1440.

    def acc(X):
        Acc = np.zeros_like(X)
        for i in range(3):
            for j in range(i + 1, 3):
                d = X[:, j] - X[:, i]; r3 = np.sum(d * d, 1) ** 1.5
                f = G * d / r3[:, None]
                Acc[:, i] += m[j] * f; Acc[:, j] -= m[i] * f
        return Acc

    h0 = P_in / nstep
    res = {}
    for direction in (+1, -1):
        h = direction * h0
        x = X.copy(); v = V.copy(); t = T_REF
        tl = T_END if direction > 0 else T_START
        nsteps = int(np.ceil(abs(tl - T_REF) / h0))
        rel = x[:, 1] - x[:, 0]; vr = v[:, 1] - v[:, 0]
        fprev = rel[:, 0] * vr[:, 0] + rel[:, 1] * vr[:, 1]
        prev = (x.copy(), v.copy(), acc(x))
        for k in range(nsteps):
            a1 = prev[2]
            k1x, k1v = v, a1
            k2x, k2v = v + 0.5 * h * k1v, acc(x + 0.5 * h * k1x)
            k3x, k3v = v + 0.5 * h * k2v, acc(x + 0.5 * h * k2x)
            k4x, k4v = v + h * k3v, acc(x + h * k3x)
            xn = x + h / 6 * (k1x + 2 * k2x + 2 * k3x + k4x)
            vn = v + h / 6 * (k1v + 2 * k2v + 2 * k3v + k4v)
            an = acc(xn)
            rel = xn[:, 1] - xn[:, 0]; vr = vn[:, 1] - vn[:, 0]
            f = rel[:, 0] * vr[:, 0] + rel[:, 1] * vr[:, 1]
            # crossing of f from - to + in forward time with planet in front (z < 0)
            if direction > 0:
                hit = (fprev < 0) & (f >= 0) & (rel[:, 2] < 0)
            else:
                hit = (fprev > 0) & (f <= 0) & (rel[:, 2] < 0)
            if hit.any():
                ii = np.where(hit)[0]
                # cubic Hermite of relative sky position between the two states (times t, t+h)
                p0 = prev[0][ii, 1] - prev[0][ii, 0]; p1 = rel[ii]
                d0 = prev[1][ii, 1] - prev[1][ii, 0]; d1 = vr[ii]
                lo = np.zeros(len(ii)); hi = np.ones(len(ii))
                def herm(s_):
                    s2 = s_ * s_; s3 = s2 * s_
                    h00 = 2 * s3 - 3 * s2 + 1; h10 = s3 - 2 * s2 + s_; h01 = -2 * s3 + 3 * s2; h11 = s3 - s2
                    pos = h00[:, None] * p0 + h10[:, None] * h * d0 + h01[:, None] * p1 + h11[:, None] * h * d1
                    g00 = 6 * s2 - 6 * s_; g10 = 3 * s2 - 4 * s_ + 1; g01 = -6 * s2 + 6 * s_; g11 = 3 * s2 - 2 * s_
                    vel = (g00[:, None] * p0 + g10[:, None] * h * d0 + g01[:, None] * p1 + g11[:, None] * h * d1) / h
                    return pos, vel
                f0s = fprev[ii]
                for _ in range(40):
                    mid = 0.5 * (lo + hi); pos, vel = herm(mid)
                    fm = pos[:, 0] * vel[:, 0] + pos[:, 1] * vel[:, 1]
                    same = np.sign(fm) == np.sign(f0s)
                    lo = np.where(same, mid, lo); hi = np.where(same, hi, mid)
                sroot = 0.5 * (lo + hi); pos, _ = herm(sroot)
                tt = t + sroot * h
                # inner barycentre z (linear interpolation) for light time
                zb0 = (M1 * prev[0][ii, 0, 2] + mp * prev[0][ii, 1, 2]) / Min
                zb1 = (M1 * xn[ii, 0, 2] + mp * xn[ii, 1, 2]) / Min
                zb = zb0 + sroot * (zb1 - zb0)
                bb = np.sqrt(pos[:, 0] ** 2 + pos[:, 1] ** 2) / Rstar
                for c, tc, b_, z_ in zip(ii, tt, bb, zb):
                    ep = int(round((tc - T0_L) / P_L))
                    res[(c, ep)] = (tc + z_ * AUD, b_, z_ * AUD)
            fprev = f
            x, v = xn, vn; t = t + h
            prev = (x.copy(), v.copy(), an)
    eps = np.arange(int(np.floor((T_START - T0_L) / P_L)) - 1, int(np.ceil((T_END - T0_L) / P_L)) + 2)
    TT = np.full((nc, len(eps)), np.nan); BB = np.full((nc, len(eps)), np.nan); LT = np.full((nc, len(eps)), np.nan)
    for (c, ep), (tc, b_, lt) in res.items():
        j = ep - eps[0]
        if 0 <= j < len(eps): TT[c, j] = tc; BB[c, j] = b_; LT[c, j] = lt
    return dict(eps=eps, T=TT, B=BB, LT=LT, cosim=cosim, dbdt_an=dbdt_an, AL1=AL1, rvsign=s_, rvcorr=c_, w_use=w_use, O_use=O_use,
                a_rel=a_rel, a1=a_rel * M2 / Mt, nout=nout, Rstar=Rstar)


def main():
    if BREF is None:
        S1 = json.load(open(f'{W}/out/s1_times_P.json')); p = S1['bline']['p']
        bref = p[0] + p[1] * (2000 + (T_REF + 2457000 - 2451544.5) / 365.25 - 2022)
    else:
        bref = BREF
    phis = np.radians(np.arange(0, 360, 2.0)); NPH = len(phis)
    phis2 = np.concatenate([phis, phis]); br = np.concatenate([np.ones(NPH), -np.ones(NPH)])
    if len(sys.argv) > 7:                       # extra null runs (not prereg): override nominal elements, e.g. '{"tp": 235.6}'
        NOM.update(json.loads(sys.argv[7]))
    rng = np.random.default_rng(20261208)
    draws = [dict(NOM)]
    for _ in range(1, max(D1, 1) + 1):
        d = {k_: NOM[k_] + ERR[k_] * rng.standard_normal() for k_ in NOM}
        d['e'] = abs(d['e']); d['M2'] = max(d['M2'], 0.05)
        draws.append(d)
    out = {}
    for di in range(D0, D1 + 1):
        el = dict(draws[di]); t0 = time.time()
        # one-iteration mean-period match on a probe config
        el['P_in'] = P_L
        pr = run(el, phis2[:1], br[:1], bref, max(nstep_probe := 200, 200))
        T = pr['T'][0]; ok = np.isfinite(T)
        pm = np.polyfit(pr['eps'][ok], T[ok], 1)[0]
        el['P_in'] = P_L * P_L / pm
        r = run(el, phis2, br, bref, NSTEP)
        for k_, v_ in r.items(): out[f'd{di}_{k_}'] = v_
        out[f'd{di}_el'] = np.array([el[k_] for k_ in ('P', 'e', 'w', 'O', 'i', 'tp', 'M1', 'M2', 'P_in')])
        print(f'draw {di}: P {el["P"]:.2f} e {el["e"]:.3f} w {el["w"]:.1f} O {el["O"]:.1f} i {el["i"]:.1f} tp {el["tp"]:.1f} M1 {el["M1"]:.3f} '
              f'M2 {el["M2"]:.3f} | P_in osc {el["P_in"]:.7f} (probe mean {pm:.7f}) rvsign {r["rvsign"]} (corr {r["rvcorr"]:+.2f}) '
              f'w_use {r["w_use"]:.1f} O_use {r["O_use"]:.1f} a1 {r["a1"]:.4f} AU A_L1 {r["AL1"]:.1f} min  {time.time() - t0:.0f} s', flush=True)
        np.savez_compressed(OUTF, phis=phis2, branch=br, bref=bref, nstep=NSTEP, **out)


if __name__ == '__main__':
    main()
