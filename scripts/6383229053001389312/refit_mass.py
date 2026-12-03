"""refit_mass.py - companion mass from an ExoPlanetLab N=1 posterior. Thiele-Innes -> a0, i;
parallax from the fit's orbit-corrected single-star draws minus DR4 tentative_parallax_bias; M1 ~ Normal(m1, sig) truncated > 0.05 (original clipped at 0.3, wrong for a 0.21 Msun star).
Prints astrometric (dark-companion) M2, spectroscopic M2 (K, i), and a0/a1. Usage: refit_mass.py npz bias m1 sig"""
import sys, numpy as np
from scipy.optimize import brentq
z = np.load(sys.argv[1], allow_pickle=True); bias, m1, sg = map(float, sys.argv[2:5])
S = dict(zip(z['names'], z['samples'].T)); rng = np.random.default_rng(1); n = len(z['samples'])
ss = dict(zip(z['single_star_names'], z['single_star'].T)); plx = rng.choice(ss['parallax'], n) - bias
A, B, F, G, P, e, K = S['A'], S['B'], S['F'], S['G'], S['P'], S['e'], np.abs(S['K_p1']) / 1e3
u = (A**2 + B**2 + F**2 + G**2) / 2; v = A*G - B*F; a0 = np.sqrt(u + np.sqrt(u**2 - v**2)); cosi = v / a0**2
sini = np.sqrt(1 - np.clip(cosi, -1, 1)**2); M1 = np.clip(rng.normal(m1, sg, n), 0.05, None)
def solve(rhs, m):
    return brentq(lambda x: x**3 / (m + x)**2 - rhs, 1e-4, 100)
fa = (a0 / plx)**3 / (P / 365.25)**2; fs = 1.0361e-7 * K**3 * P * (1 - e**2)**1.5 / sini**3
idx = rng.choice(n, 4000, replace=False)
Ma = np.array([solve(fa[i], M1[i]) for i in idx]); Ms = np.array([solve(fs[i], M1[i]) for i in idx])
a1 = K * 86400 * P * np.sqrt(1 - e**2) / (2 * np.pi * sini) / 1.495978707e8 * plx; r = a0 / a1
q = lambda x: f'{np.median(x):.3f} ({np.percentile(x,16):.3f}-{np.percentile(x,84):.3f})'
print(f'a0 mas {q(a0)}  i deg {q(np.degrees(np.arccos(np.abs(cosi))))}  P {q(P)}  e {q(e)}  K km/s {q(K)}  plx_corr {q(plx)}')
print(f'M2 astrometric (dark) {q(Ma)}  MJ {np.median(Ma)*1047.57:.1f} P(>0.075) {np.mean(Ma>0.075):.3f}')
print(f'M2 spectroscopic (K,i) {q(Ms)}  MJ {np.median(Ms)*1047.57:.1f} P(>0.075) {np.mean(Ms>0.075):.3f}')
print(f'a0/a1 {np.median(r):.3f} +- {np.std(r):.3f}')
