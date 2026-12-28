"""Free search for repeated dimming, at all phases and at periods within 10 per cent of the DR4 orbital period, and 200 controls in which
blocks of the light (0.15 of the period long) are shuffled. Uses 02_light_plain_running_median.csv, which was made without knowledge of
the eclipse times. Needs numba. usage: search_period.py [star] [number of controls]. About 10 minutes for all stars with 200 controls.
Columns: gain of the real light, highest and middle gain of the controls, controls as good as the real light."""
import sys, numpy as np, numba as nb
from common import table, light, stars
LENGTHS = np.array([.008, .012, .018, .027, .04, .06, .09, .12]); NB = 160

@nb.njit(fastmath=True)
def scan(t, Y, W, which, periods, widths):
    ns = W.shape[0]; n = len(t); best = -1.; bp = b0 = bq = 0.; sw = np.zeros((ns, 2 * NB + 1)); sy = np.zeros((ns, 2 * NB + 1)); tot = np.zeros(ns)
    for i in range(n): tot[which[i]] += W[which[i], i]
    for p in periods:
        sw[:] = 0; sy[:] = 0
        for i in range(n):
            f = t[i] / p; f -= np.floor(f); j = int(f * NB); k = which[i]; sw[k, j + 1] += W[k, i]; sy[k, j + 1] += W[k, i] * Y[k, i]
        for k in range(ns):
            for j in range(NB): sw[k, NB + j + 1] = sw[k, j + 1]; sy[k, NB + j + 1] = sy[k, j + 1]
            for j in range(2 * NB): sw[k, j + 1] += sw[k, j]; sy[k, j + 1] += sy[k, j]
        for q in widths:
            for j in range(NB):
                g = 0.
                for k in range(ns):
                    w = sw[k, j + q] - sw[k, j]
                    if w <= 0 or tot[k] <= 0: continue
                    y = sy[k, j + q] - sy[k, j]; r = w / tot[k]
                    if r < .5: z = y * y / w / (1 - r); g += z if y > 0 else -z
                if g > best: best = g; bp = p; b0 = (j + q / 2) / NB; bq = q / NB
    return best, bp, b0, bq

def pack(X):
    n = sum(len(x[0]) for x in X); Y = np.zeros((len(X), n)); W = np.zeros((len(X), n)); which = np.zeros(n, np.int64); a = 0
    for k, (t, y, s) in enumerate(X): m = len(t); Y[k, a:a + m] = y - np.median(y); W[k, a:a + m] = 1 / s ** 2; which[a:a + m] = k; a += m
    return np.concatenate([x[0] for x in X]) - 2.45e6, Y, W, which

def shuffled(X, rng, P):
    out = []
    for t, y, s in X:
        b = np.floor((t + rng.uniform(0, 1e4)) / (.15 * P)).astype(int); u = np.unique(b); rng.shuffle(u); r = np.concatenate([y[b == k] for k in u]); out.append((t, np.roll(r, rng.integers(len(r))), s))
    return out

if __name__ == '__main__':
    o = table('04_dr4_orbits.csv').drop_duplicates('star').set_index('star'); orbit, orbit_id = o.period, o.source_id; n = int(sys.argv[2]) if len(sys.argv) > 2 else 200; widths = np.unique(np.maximum(1, np.round(LENGTHS * NB).astype(int)))
    print('star\tdata\tperiod_d\torbit_d\tgain\tcontrols_max\tcontrols_median\tcontrols_as_good')
    for s in ([sys.argv[1]] if len(sys.argv) > 1 else stars()):
        L = light('02_light_plain_running_median.csv', s); P = orbit[s]; gid = int(orbit_id[s])
        for lab, key in (('all', ''), ('ASAS-SN', 'ASASSN'), ('Harvard plates', 'DASCH'), ('ASAS-3', 'ASAS3')):
            X = [v for b, v in L.items() if b.startswith(key)]
            if not X: continue
            rng = np.random.default_rng(gid % 10 ** 6 + len(lab)); t, Y, W, k = pack(X); per = 1 / np.arange(1 / (1.1 * P), 1 / (.9 * P), .008 / np.ptp(t)); g = scan(t, Y, W, k, per, widths)
            c = np.array([scan(*pack(shuffled(X, rng, P)), per, widths)[0] for _ in range(n)])
            print('%s\t%s\t%.4f\t%.3f\t%.0f\t%.0f\t%.0f\t%d of %d' % (s, lab, g[1], P, g[0], c.max(), np.median(c), (c >= g[0]).sum(), n), flush=True)
