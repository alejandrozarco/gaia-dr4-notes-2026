"""dr4_mass_mc.py - this analysis's M2 from the DR4 catalogue rows (Monte Carlo, diagonal errors): (1) OrbitalAlternative (astrometry
only) a0 -> dark M2; (2) AstroSpectroSB1 a0 -> dark M2; (3) AstroSpectroSB1 K1 + i -> spectroscopic M2. M1 = 0.2105+-0.010."""
import sys, numpy as np, pandas as pd
from scipy.optimize import brentq
D = sys.argv[1]; o = pd.read_csv(f'{D}/data/dr4_nss_two_body_orbit.csv').set_index('solution_type'); g = pd.read_csv(f'{D}/data/dr4_gaia_source.csv').iloc[0]
rng = np.random.default_rng(2); n = 20000; M1 = rng.normal(0.2105, 0.010, n)
plx = rng.normal(g.parallax - g.tentative_parallax_bias, np.hypot(g.parallax_error, 0.02), n)
N = lambda r, c: rng.normal(r[c], r[c + '_error'], n)
sol = lambda rhs, m: np.array([brentq(lambda x: x**3/(mm+x)**2 - rr, 1e-5, 10) for rr, mm in zip(rhs, m)])
q = lambda x: f'{np.median(x):.4f} ({np.percentile(x,16):.4f}-{np.percentile(x,84):.4f}) Msun = {np.median(x)*1047.57:.1f} MJ ({np.percentile(x,16)*1047.57:.1f}-{np.percentile(x,84)*1047.57:.1f}); P(>0.075 Msun) {np.mean(x>0.075):.4f}'
for st in ['OrbitalAlternative', 'AstroSpectroSB1']:
    r = o.loc[st]; a0 = N(r, 'semi_major_axis'); P = N(r, 'period')/365.25
    print(f'{st} dark (a0={r.semi_major_axis:.3f}): M2 {q(sol((a0/plx)**3/P**2, M1))}')
r = o.loc['AstroSpectroSB1']; K = N(r, 'semi_amplitude_primary'); i = np.radians(N(r, 'inclination')); e = r.eccentricity
fm = 1.0361e-7*K**3*r.period*(1-e**2)**1.5
print(f'AstroSpectroSB1 spectroscopic (K1 {r.semi_amplitude_primary:.2f}, i {r.inclination:.1f}): f(M) {np.median(fm):.3e}; M2 {q(sol(fm/np.sin(i)**3, M1))}')
print(f'   M2 sin i (minimum, from K1 only): {q(sol(fm, M1))}')
a1 = r.semi_amplitude_primary*86400*r.period*np.sqrt(1-e**2)/(2*np.pi*np.sin(np.radians(r.inclination)))/1.495978707e8*(g.parallax-g.tentative_parallax_bias)
print(f'a1 (from K1, i) {a1:.3f} mas vs a0 {r.semi_major_axis:.3f} mas -> a0/a1 {r.semi_major_axis/a1:.3f}')
