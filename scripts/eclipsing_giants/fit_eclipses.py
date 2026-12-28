"""Period, time, length and depths of the eclipses (Table 1 of the note on the eclipsing giants) from 01_light_eclipses_masked.csv.
Shape: one trapezoid with a depth per series. Times: a robust cost curve for every eclipse and series, then the best straight
clock through all of them; errors from 300 resamplings of the curves. A few minutes for all stars.
usage: fit_eclipses.py [star]      (the last column repeats the value of 05_results.csv)
Option --holdout: ASAS-SN data of the last 700 days left out, then the eclipses in them compared with the forecast."""
import sys, numpy as np
from scipy.optimize import minimize, least_squares
from common import table, light, fold, trapezoid, mad
RNG = np.random.default_rng(11); CAP = 9.
_x = np.arange(-24, 25) / 161 * 2; KER = np.exp(-.5 * (_x / .05) ** 2); KER /= KER.sum()

def shape(D, P, T, W0, g0):
    B = list(D); sel = {b: abs(fold(D[b][0], P, T)) < 3.2 * W0 for b in B}
    def width(q):
        W = W0 * np.exp(np.clip(q[2], -1.5, 1.5)); return W, max(min(W, g0 * np.exp(np.clip(q[3], -2.5, 2.5))), .05 * W0)
    def f(q):
        W, g = width(q); r = []
        for i, b in enumerate(B):
            t, y, s = D[b]; k = sel[b]; x = fold(t, P + q[1] * W0 / 40000, T + q[0] * W0)
            r.append((y[k] - q[4 + i] * trapezoid(x[k], W, g)) / s[k])
        return np.concatenate(r)
    best = None
    for w in (0, -.3, .3):
        for a in (0, -.25, .25):
            z = least_squares(f, [a, 0, w, 0] + [.2] * len(B), loss='soft_l1', f_scale=1.5, x_scale=[.1, .2, .1, .4] + [.05] * len(B))
            if best is None or z.cost < best.cost: best = z
    q = best.x; W, g = width(q)
    return P + q[1] * W0 / 40000, T + q[0] * W0, W, g, dict(zip(B, q[4:]))

def curves(D, P, T, W, g, dep, after=None):
    """cost against a shift of the mid-time, for each (series, eclipse number)"""
    C = {}; G = np.linspace(-W, W, 161)
    for b, (t, y, s) in D.items():
        n = np.round((t - T) / P).astype(int); x = t - T - n * P; k = abs(x) < 2.1 * W + g / 2
        if after: k &= t > after
        for c in np.unique(n[k]):
            j = k & (n == c)
            if ((abs(x) < 1.5 * W) & j).sum() < 1: continue
            r = (y[j][None] - dep[b] * trapezoid(x[j][None] - G[:, None], W, g)) / s[j][None]
            C[(b, c)] = np.convolve(np.pad(np.minimum(r * r, CAP).sum(1), 24, mode='edge'), KER, 'valid')
    return G, C

def clock(G, C, keys, W):
    """shift at eclipse 0 and change of period with the lowest summed cost"""
    n = np.array([k[1] for k in keys]); M = np.array([C[k] for k in keys]); nb = np.average(n, weights=np.ptp(M, axis=1) + 1e-9); sp = max(1, np.ptp(n)); i0 = np.arange(len(n))
    def cost(a, d):
        i = (np.clip(a + d * (n - nb), G[0], G[-1]) - G[0]) / (G[1] - G[0]); j = np.minimum(i.astype(int), len(G) - 2); w = i - j
        return (M[i0, j] * (1 - w) + M[i0, j + 1] * w).sum()
    z = min((cost(a, d), a, d) for a in np.linspace(-.5 * W, .5 * W, 21) for d in np.linspace(-.9 * W, .9 * W, 37) / sp * 2)
    x = [z[1] / W, z[2] * sp / W]
    r = minimize(lambda q: cost(q[0] * W, q[1] * W / sp), x, method='Nelder-Mead', options=dict(xatol=1e-4, fatol=1e-3, initial_simplex=[x, [x[0] + .04, x[1]], [x[0], x[1] + .08]]))
    return r.x[0] * W - r.x[1] * W / sp * nb, r.x[1] * W / sp

def ephemeris(D, start, n_boot=300):
    P, T, W, g = start
    for _ in range(2): P, T, W, g, dep = shape(D, P, T, W, g)
    dep = {b: max(v, 0.) for b, v in dep.items()}; G, C = curves(D, P, T, W, g, dep); keys = [c for c in C if np.ptp(C[c]) > 1]
    a, d = clock(G, C, keys, W); B = []
    for _ in range(n_boot):
        kk = [keys[i] for i in RNG.integers(0, len(keys), len(keys))]
        if len({c[1] for c in kk}) >= 3: B.append(clock(G, C, kk, W))
    return dict(P=P + d, T=T + a, W=W, g=g, dep=dep, boot=np.array(B), Pref=P, Tref=T, n=len({c[1] for c in keys}))

def forecast(o, n):
    """time and error of eclipse n; the error is never below 5 per cent of the length"""
    t = o['T'] + n * o['P']; x = o['Tref'] + o['boot'][:, 0] + n * (o['Pref'] + o['boot'][:, 1]); lo, hi = np.percentile(x - t, [2.5, 97.5])
    return t, max(mad(x), (hi - lo) / 4, .05 * o['W'])

if __name__ == '__main__':
    R = table('05_results.csv'); arg = [a for a in sys.argv[1:] if a[0] != '-']; Z = []
    for _, r in R.iterrows():
        if arg and r.star != arg[0]: continue
        D = light('01_light_eclipses_masked.csv', r.star); start = (r.start_period_d, r.start_mid_bjd, r.start_length_d, r.start_ingress_d); o = ephemeris(D, start)
        print('%-24s P %.4f +- %.4f d  mid-eclipse %.3f +- %.3f  length %.2f  ingress %.2f  %s  eclipses with data %d   [table %.4f %.3f]' % (r.star, o['P'], mad(o['boot'][:, 1]), o['T'], mad(o['boot'][:, 0]), o['W'], o['g'], {b: round(float(v), 3) for b, v in o['dep'].items()}, o['n'], r.period_d, r.mid_eclipse_bjd), flush=True)
        if '--holdout' not in sys.argv or 'shallow' in r.star: continue
        A = [b for b in D if b.startswith('ASASSN')]; last = max(D[b][0].max() for b in A); cut = last - 700
        H = {b: tuple(v[(D[b][0] <= cut) | (b not in A)] for v in D[b]) for b in D}; h = ephemeris({b: v for b, v in H.items() if len(v[0]) > 20}, start)
        G, C = curves({b: D[b] for b in A}, h['P'], h['T'], h['W'], h['g'], {b: h['dep'].get(b, o['dep'][b]) for b in A}, after=cut)
        inside = lambda c: sum(((abs(D[b][0] - h['T'] - c * h['P']) < .4 * h['W']) & (D[b][0] > cut)).sum() for b in A)
        kk = [c for c in C if inside(c[1]) >= 1]
        if sum(inside(c) for c in {c[1] for c in kk}) < 3: print('    hold-out: not covered'); continue
        M = sum(C[c] for c in kk); i = M.argmin(); npt = sum(((abs(D[b][0] - h['T'] - c * h['P']) < 1.6 * h['W']) & (D[b][0] > cut)).sum() for b, c in kk)
        em = max(np.ptp(G[M < M.min() + max(1, M.min() / max(1, npt))]) / 2, .02 * h['W']); ep = np.median([forecast(h, c[1])[1] for c in kk]); Z.append(G[i] / np.hypot(em, ep))
        print('    hold-out: %d eclipses, seen %+.2f d from the forecast, errors %.2f (seen) and %.2f (forecast): %+.2f sigma' % (len(kk), G[i], em, ep, Z[-1]), flush=True)
    if Z: print('hold-out, %d stars: rms %.2f, largest %.2f sigma' % (len(Z), np.sqrt(np.mean(np.square(Z))), np.abs(Z).max()))
