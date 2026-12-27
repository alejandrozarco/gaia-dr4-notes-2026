"""The delay from the periods and epochs that the TESS-SPOC pipeline itself published (data validation files at MAST, *_dvr.xml).
Values: data file 06. Same photons as delay.py, other pipeline and other dip model. Every run gives an epoch and a period of the
.4143 d dips; the pair's clock plus -q z(t) predicts both. Fitted: constant, period, q."""
import os, sys, numpy as np
import orbit
D = np.genfromtxt(os.path.join(orbit.DATA, '06_tess_spoc_epochs_and_periods.tsv'), names=True, dtype=None, encoding='utf8'); half = .8285494 / 2; T0 = 2882.4455
def run(d):   # middle of the run, its epoch and error there, apparent period and error
    n = np.arange(d['dips_expected']); t = d['epoch'] + n * d['period']; c = np.linalg.lstsq(np.c_[np.ones(len(n)), n - n.mean()], -orbit.z(t), rcond=None)[0]     # expected delay in s for q = 1: at the middle, per dip
    m = d['epoch'] + n.mean() * d['period']; cyc = round((d['epoch'] - T0) / half) + n.mean(); em = d['period_error'] * len(n) / np.sqrt(12)
    return [((m - T0 - cyc * half) * 86400, em * 86400, 1, cyc, c[0]), ((d['period'] - half) * 86400, d['period_error'] * 86400, 0, 1, c[1])]
R = np.array([x for d in D for x in run(d)]); y, s = R[:, 0], R[:, 1]
def fit(A):
    W = A / s[:, None]; V = np.linalg.inv(W.T @ W); x = V @ W.T @ (y / s); r = (y - A @ x) / s; return x, np.sqrt(np.diag(V)), r @ r, r
x, e, c, r = fit(R[:, 2:]); x0, _, c0, _ = fit(R[:, 2:4]); k = max(1, np.sqrt(c / 5))
print('q %.3f +- %.3f (formal %.3f), chi2 %.1f for 5; without delay %.0f for 6; pair period %.8f d' % (x[2], e[2] * k, e[2], c, c0, 2 * (half + x[1] / 86400)))
for i, d in enumerate(D): print('  run %-6s middle: seen %.0f +- %.0f s, left over %.0f s; period x 2: %.6f +- %.6f, expected %.6f, without delay %.6f' % (d['run'], y[2 * i], s[2 * i], r[2 * i] * s[2 * i], 2 * d['period'], 2 * d['period_error'], 2 * (half + (R[2 * i + 1, 2:] @ x) / 86400), 2 * (half + x0[1] / 86400)))
