"""Light delay of the .83 d pair of TIC 407212972. One common light shape (10 harmonics), one time shift per half sector,
then shift = constant + period term - q * z(t), where z is the giant's light path (orbit.py) and q = mass of giant / mass of pair.
usage: delay.py LIGHT OUT     LIGHT = folder filled by fetch.py; writes OUT/shifts.tsv, OUT/delay.json, OUT/folded.tsv (data files 03, 05, 04). 10 s."""
import os, sys, re, glob, json, numpy as np
from astropy.io import fits
from scipy.interpolate import BSpline
import orbit
P0, TREF, NH = .8285494, 2882.45, 10; h = np.arange(1, NH + 1)

def read(f):
    d = fits.open(f)[1].data; bad = 0xffff if 'spoc' in f else 4095
    t, y = np.array(d['TIME'], float), np.array(d['SAP_FLUX'], float); g = np.isfinite(t) & np.isfinite(y) & ((np.array(d['QUALITY']) & bad) == 0)
    return int(re.search(r'-?s(\d{4})', f.split('/')[-1]).group(1)), t[g], y[g]

def stretches():
    out = []
    for f in sorted(glob.glob(os.path.join(sys.argv[1], '*qlp*.fits'))) + sorted(glob.glob(os.path.join(sys.argv[1], '*spoc*.fits'))):
        s, t, y = read(f); c = np.argmax(np.diff(t)) + 1
        for i, x in enumerate((slice(0, c), slice(c, None))):
            tt, yy = t[x], y[x] / np.median(y[x])
            if np.ptp(tt) < 4: continue
            n = max(2, int(round(np.ptp(tt) / 1.5))); k = np.r_[[tt[0]] * 3, np.linspace(tt[0], tt[-1], n + 1), [tt[-1]] * 3]
            B = BSpline.design_matrix(np.clip(tt, tt[0], tt[-1] - 1e-9), k, 3).toarray(); p = 2 * np.pi * (tt / P0)[:, None] * h; M = np.c_[B, np.cos(p), np.sin(p)]; g = np.ones(len(tt), bool)
            for _ in range(8): c_ = np.linalg.lstsq(M[g], yy[g], rcond=None)[0]; r = yy - M @ c_; sd = 1.4826 * np.median(abs(r[g])); g = abs(r) < 4 * sd
            Q, _ = np.linalg.qr(B[g]); v = yy[g] / (B @ c_[:B.shape[1]])[g] - 1
            out.append(dict(s=s, i=i + 1, t=tt[g], Q=Q, y=v - Q @ (Q.T @ v), sd=sd, cad=np.median(np.diff(tt)), tm=tt[g].mean()))
    return out

def shape(t, tau, cad):
    p = 2 * np.pi * ((t - tau / 86400 - TREF) / P0)[:, None] * h; s = np.sinc(h * cad / P0)
    return np.c_[np.cos(p) * s, np.sin(p) * s], np.c_[-np.sin(p) * s * h, np.cos(p) * s * h] * (-2 * np.pi / P0 / 86400)

def shifts(st, ys=None):
    """time shift of every stretch in s (+ = late), its error from half-day blocks, coefficients of the shape, residuals"""
    ys = ys or [a['y'] for a in st]; tau = np.zeros(len(st))
    for _ in range(6):
        N = np.zeros((2 * NH, 2 * NH)); b = np.zeros(2 * NH); C = []; keep = []
        for a, y, u in zip(st, ys, tau):
            X, dX = shape(a['t'], u, a['cad']); X -= a['Q'] @ (a['Q'].T @ X); dX -= a['Q'] @ (a['Q'].T @ dX); C.append((X, dX)); N += X.T @ X / a['sd'] ** 2; b += X.T @ y / a['sd'] ** 2
        x = np.linalg.solve(N, b)
        for j, ((X, dX), y) in enumerate(zip(C, ys)):
            A = np.c_[dX @ x, X @ x]; q = np.linalg.lstsq(A, y, rcond=None)[0]; tau[j] += q[0] / q[1]; keep.append((A, y - A @ q, q[1]))
        off = tau.mean(); tau -= off
    er = []
    for a, (A, r, amp) in zip(st, keep):
        k = np.floor(a['t'] / .5).astype(int); u = np.unique(k); S = np.array([A[k == i].T @ r[k == i] for i in u]); I = np.linalg.inv(A.T @ A)
        er.append(np.sqrt((I @ (S.T @ S) @ I)[0, 0] * len(u) / (len(u) - 2)) / amp)
    return tau, np.array(er), x, [k[1] for k in keep]

def solve(tm, tau, er, jit=0., delay=True, o=orbit.DPAC, turn=0.):
    A = np.c_[np.ones(len(tm)), (tm - 2400) / 1000]; A = np.c_[A, -orbit.z(tm, o, turn)] if delay else A
    s = np.hypot(er, jit); W = A / s[:, None]; V = np.linalg.inv(W.T @ W); x = V @ W.T @ (tau / s); r = tau - A @ x
    return x, V, float(((r / s) ** 2).sum()), r

def scatter(tm, tau, er, **k):
    j = 0.
    while solve(tm, tau, er, j, **k)[2] > len(tm) - 3 and j < 200: j += .5
    return j

if __name__ == '__main__':
    st = stretches(); tau, er, co, res = shifts(st); tm = np.array([a['tm'] for a in st]); S = np.array([a['s'] for a in st])
    x1, V1, c1, _ = solve(tm, tau, er); _, _, c0, _ = solve(tm, tau, er, delay=False); jit = scatter(tm, tau, er); x, V, c, r = solve(tm, tau, er, jit); q, eq = x[2], np.sqrt(V[2, 2])
    print('q %.4f +- %.4f, extra scatter %.1f s; without it q %.4f +- %.4f chi2 %.1f for 13; no delay chi2 %.0f for 14' % (q, eq, jit, x1[2], np.sqrt(V1[2, 2]), c1, c0))
    with open(os.path.join(sys.argv[2], 'shifts.tsv'), 'w') as f:
        f.write('sector\tpart\tBTJD_mean\tshift_s\terror_s\tleft_over_s\n')
        for a, u, v, w in zip(st, tau, er, r): f.write('%d\t%d\t%.2f\t%.1f\t%.1f\t%.1f\n' % (a['s'], a['i'], a['tm'], u, v, w))
    loo = {int(s): round(float(solve(tm[S != s], tau[S != s], er[S != s], jit)[0][2]), 3) for s in np.unique(S)}; print('one sector left out', loo)
    P = orbit.DPAC['P']; turns = np.arange(0, P, 5.); G = [solve(tm, tau, er, jit, turn=d) for d in turns]; deg = np.minimum(turns, P - turns) / P * 360
    far = [(g[2], g[0][2], d) for g, d in zip(G, deg) if d > 60 and g[0][2] > 0]; n1 = min(far); close = max(d for g, d in zip(G, deg) if g[0][2] > 0 and g[2] < c + 4)
    print('orbit turned in time: true chi2 %.1f; best beyond 60 deg with q > 0: %.0f; within +4 only up to %.0f deg' % (c, n1[0], close))
    g = S < 85; xh, Vh, _, _ = solve(tm[g], tau[g], er[g], jit); A = np.c_[np.ones(len(tm)), (tm - 2400) / 1000, -orbit.z(tm)][~g]; D = tau[~g] - A @ xh; W = A @ Vh @ A.T + np.diag(er[~g] ** 2 + jit ** 2); ch = D @ np.linalg.solve(W, D)
    print('sectors 85, 86 predicted from the others: seen - predicted', D.round(0), 'errors', np.sqrt(np.diag(W)).round(0), 'chi2 %.1f for 4' % ch)
    rng = np.random.default_rng(5); M = []
    for q0 in (0., .4, .76):
        for _ in range(10):
            ys = []
            for a, e in zip(st, res):
                X, _ = shape(a['t'], 0., a['cad']); X, _ = shape(a['t'], 0., a['cad']) if q0 == 0 else shape(a['t'], -q0 * orbit.z(a['t']), a['cad'])
                k = np.floor(a['t'] / .5).astype(int); k -= k.min(); y = X @ co + e * rng.choice([-1, 1], k.max() + 1)[k]; ys.append(y - a['Q'] @ (a['Q'].T @ y))
            t2, e2, _, _ = shifts(st, ys); j2 = scatter(tm, t2, e2); y2 = solve(tm, t2, e2, j2); M.append((q0, y2[0][2], np.sqrt(y2[1][2, 2])))
    M = np.array(M); d = M[:, 1] - M[:, 0]; n = int((abs(d) < 2 * M[:, 2]).sum())
    print('made-up delays: %d of 30 within 2 errors, mean offset %+.4f, scatter %.4f, mean error %.4f; mean by q' % (n, d.mean(), d.std(), M[:, 2].mean()), [round(float(M[M[:, 0] == u, 1].mean()), 4) for u in (0., .4, .76)])
    O = orbit.draws(2000, np.random.default_rng(6)); qo = np.array([solve(tm, tau, er, jit, o=o)[0][2] for o in O]); print('q over orbits drawn from the DPAC errors: mean %.4f scatter %.4f' % (qo.mean(), qo.std()))
    alt = {'Orbital (DPAC, astrometry)': dict(P=671.02767, Tp=102.60596, e=.0819725, w=206.35006, K=orbit.DPAC['K']), 'own fit, astrometry and velocities': dict(P=671.38574, Tp=2834.81756 + 2455197.5 - 2457936.875, e=.0976958, w=np.degrees(-2.7534234) % 360, K=21.471117)}
    qa = {k: round(float(solve(tm, tau, er, scatter(tm, tau, er, o=o), o=o)[0][2]), 4) for k, o in alt.items()}; print('   other orbits', qa)
    tot = np.sqrt(eq ** 2 + qo.std() ** 2 + .005 ** 2); R = np.random.default_rng(7); n = 20000; oo = orbit.draws(n, R); m = np.array([orbit.masses(q + tot * R.normal(), o['K'], o['P'], o['e'], orbit.INC + orbit.INC_ERR * R.normal()) for o in oo])
    print('q %.3f +- %.3f with orbit and .005; pair %.2f +- %.2f, giant %.2f +- %.2f Msun' % (q, tot, *[f(m[:, k]) for k in (0, 1) for f in (np.mean, np.std)]))
    pg = np.linspace(0, 1, 40001); X, _ = shape(TREF + pg * P0, 0., 0.); y = X @ co; mag = -1085.7 * np.log1p(y)
    pm = (pg + .25) % 1 - .25; i1 = np.argmax(np.where(abs(pm) < .2, mag, -99)); i2 = np.argmax(np.where(abs(pg - .5) < .2, mag, -99)); print('faintest at phase %.4f and %.4f, %.2f and %.2f mmag below the brightest' % (pm[i1], pg[i2], mag[i1] - mag.min(), mag[i2] - mag.min()))
    json.dump(dict(q=q, error=eq, error_total=tot, orbit_part=qo.std(), extra_scatter_s=jit, q_plain=x1[2], error_plain=np.sqrt(V1[2, 2]), chi2_delay=c1, chi2_no_delay=c0, leave_out=loo, other_orbits=qa, masses=dict(pair=[m[:, 0].mean(), m[:, 0].std()], giant=[m[:, 1].mean(), m[:, 1].std()]),
                   x=x.tolist(), V=V.tolist(), P0=P0, TREF=TREF, coef=co.tolist(), dip_phase=[float(pm[i1]), float(pg[i2])], dip_mmag=[float(mag[i1] - mag.min()), float(mag[i2] - mag.min())], control=dict(within2=int((abs(d) < 2 * M[:, 2]).sum()), of=30, offset=d.mean(), scatter=d.std()), holdout_chi2=ch, turned_best_far=n1[0]),
              open(os.path.join(sys.argv[2], 'delay.json'), 'w'), indent=1, default=float)
    ph = np.concatenate([((a['t'] - (x[0] + x[1] * (a['t'] - 2400) / 1000 - q * orbit.z(a['t'])) / 86400 - TREF) / P0) % 1 for a in st]); pu = np.concatenate([((a['t'] - TREF) / P0) % 1 for a in st])
    fl = np.concatenate([a['y'] for a in st]); w = np.concatenate([np.full(len(a['t']), 1 / a['sd'] ** 2) for a in st]); k = np.floor(ph * 80).astype(int)
    with open(os.path.join(sys.argv[2], 'folded.tsv'), 'w') as f:
        f.write('phase_mean\tmmag_mean\tmmag_error\tpoints\n')
        for i in range(80):
            b = k == i; v = np.average(fl[b], weights=w[b]); f.write('%.5f\t%.3f\t%.3f\t%d\n' % (np.average(ph[b], weights=w[b]), -1085.7 * np.log1p(v), 1085.7 / np.sqrt(w[b].sum()), b.sum()))
