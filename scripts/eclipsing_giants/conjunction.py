"""When is the visible star in front? Kepler fit of the Gaia DR4 epoch velocities (03_dr4_epoch_velocities.csv) with the period of the
eclipses, and once with the period free, against the mid-eclipse times of 05_results.csv. Errors from 150 made-up velocity sets."""
import numpy as np
from scipy.optimize import least_squares
from common import table, stars, mad

def true_anomaly(M, e):
    E = M + e * np.sin(M)
    for _ in range(12): E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    return 2 * np.arctan2(np.sqrt(1 + e) * np.sin(E / 2), np.sqrt(1 - e) * np.cos(E / 2))
def velocity(q, t, P, tm):       # q = systemic velocity, K, e sin w, e cos w, mean longitude at tm, change of the period (1/1000)
    e = min(np.hypot(q[2], q[3]), .95); w = np.arctan2(q[2], q[3]); P = P * (1 + q[5] * 1e-3)
    return q[0] + q[1] * (np.cos(true_anomaly(q[4] - w + 2 * np.pi * (t - tm) / P, e) + w) + e * np.cos(w))
def in_front(q, P, tm):          # visible star nearest to us: true anomaly + w = 270 deg
    e = np.hypot(q[2], q[3]); w = np.arctan2(q[2], q[3]); n = 1.5 * np.pi - w; P = P * (1 + q[5] * 1e-3)
    E = 2 * np.arctan2(np.sqrt(1 - e) * np.sin(n / 2), np.sqrt(1 + e) * np.cos(n / 2)); x = tm + (E - e * np.sin(E) - q[4] + w) / 2 / np.pi * P
    return x + np.round((tm - x) / P) * P
def fit(t, v, s, P, free, tm, q0=None):
    best = None
    for l in (np.linspace(0, 2 * np.pi, 9)[:-1] if q0 is None else [q0[4]]):
        x = [np.median(v), max(np.ptp(v) / 2, 1), .01, .01, l, 0.] if q0 is None else list(q0)
        b = least_squares(lambda q: (v - velocity(np.r_[q[:5], q[5] * free], t, P, tm)) / s, x, loss='soft_l1', bounds=([-1e3, 0, -.9, -.9, -50, -60], [1e3, 200, .9, .9, 50, 60]), x_scale=[1, 1, .05, .05, .1, 1])
        if best is None or b.cost < best.cost: best = b
    return np.r_[best.x[:5], best.x[5] * free]

if __name__ == '__main__':
    V = table('03_dr4_epoch_velocities.csv'); R = table('05_results.csv').set_index('star'); print('star\tperiod\tvelocities\tperiod_d\tK_km_s\tK_error\te\te_error\trms_km_s\tfront_minus_eclipse_d\terror_d')
    for s in stars():
        d = V[V.star == s]; t, v, e = d.bjd.values, d.rv_km_s.values, d.rv_error_km_s.values; r = R.loc[s]; tm = t.mean(); rng = np.random.default_rng(5); P, T = r.period_d, r.mid_eclipse_bjd
        for free in (0, 1):
            q = fit(t, v, e, P, free, tm); res = v - velocity(q, t, P, tm); c = 4 * mad(res) + .01; extra = np.sqrt(max(0, (np.clip(res, -c, c) ** 2).sum() / max(len(t) - 5 - free, 1) - np.mean(e ** 2))); s2 = np.hypot(e, extra)
            q = fit(t, v, s2, P, free, tm, q); m = velocity(q, t, P, tm); x = in_front(q, P, tm); n = np.round((x - T) / P); B = []
            for _ in range(150):
                q2 = fit(t, m + rng.normal(0, s2), s2, P, free, tm, q); B.append(((in_front(q2, P, tm) - x + P / 2) % P - P / 2, q2[1], np.hypot(q2[2], q2[3])))
            B = np.array(B); err = np.sqrt(mad(B[:, 0]) ** 2 + r.mid_eclipse_error_d ** 2 + (n * r.period_error_d) ** 2)
            print('%s\t%s\t%d\t%.3f\t%.2f\t%.2f\t%.3f\t%.3f\t%.2f\t%+.2f\t%.2f' % (s, 'free' if free else 'of the eclipses', len(t), P * (1 + q[5] * 1e-3), q[1], mad(B[:, 1]), np.hypot(q[2], q[3]), mad(B[:, 2]), np.std(v - m), x - T - n * P, err), flush=True)
