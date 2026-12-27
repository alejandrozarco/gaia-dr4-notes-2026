"""Outer orbit from the TESS shifts alone, nothing taken from Gaia: circle with free period, phase and size, plus a free clock.
Made after the first results were known. Input: data file 03."""
import os, numpy as np
import orbit
d = np.genfromtxt(os.path.join(orbit.DATA, '03_time_shifts.tsv'), names=True); t, y, s = d['BTJD_mean'], d['shift_s'], d['error_s']
def fit(P):
    a = 2 * np.pi * (t - 2882.45) / P; A = np.c_[np.ones(16), (t - 2882.45) / 1000, np.cos(a), np.sin(a)] / s[:, None]
    x = np.linalg.lstsq(A, y / s, rcond=None)[0]; r = y / s - A @ x; return r @ r, np.hypot(x[2], x[3]), (np.arctan2(x[3], x[2]) / 2 / np.pi % 1) * P + 2882.45
f = np.arange(1 / 3000., 1 / 50., 2e-6); P = 1 / f; R = np.array([fit(p) for p in P]); i = R[:, 0].argmin(); ok = R[:, 0] < R[i, 0] + 4
print('circle, all free, 50 to 3000 d: best P %.0f d, chi2 %.1f for 11, half size %.0f s; within +4: %.0f to %.0f d' % (P[i], R[i, 0], R[i, 1], P[ok].min(), P[ok].max()))
m = np.flatnonzero((R[1:-1, 0] < R[:-2, 0]) & (R[1:-1, 0] < R[2:, 0])) + 1; m = m[np.argsort(R[m, 0])][:6]
print('lowest minima (P, chi2, half size s):', [(round(P[j]), round(float(R[j, 0]), 1), round(float(R[j, 1]))) for j in m])
g = np.linspace(2700, 2700 + orbit.DPAC['P'], 20000); lt = g[np.argmin(orbit.z(g))]; D = (R[i, 2] - lt + P[i] / 2) % P[i] - P[i] / 2
print('latest dips: circle BTJD %.0f, Gaia orbit %.0f, difference %.0f d (period %.0f)' % (R[i, 2], lt, D, P[i]))
A = np.c_[np.ones(16), (t - 2882.45) / 1000, ((t - 2882.45) / 1000) ** 2] / s[:, None]
for n, w in ((2, 'steady clock'), (3, 'steady change of the period')): r = y / s - A[:, :n] @ np.linalg.lstsq(A[:, :n], y / s, rcond=None)[0]; print('%s: chi2 %.0f for %d' % (w, r @ r, 16 - n))
