"""Companion mass from a Gaia DR4 nss_two_body_orbit row, by Monte Carlo over the catalogue errors (correlations ignored).
usage: python mass_from_catalogue_row.py <nss_two_body_orbit.csv> <source_id> <solution_type> <M1_lo> <M1_hi> [parallax_bias_mas] [limit_msun]
M1 is drawn uniformly between M1_lo and M1_hi (Msun), or from a normal distribution when given as n<mean> <sigma>. parallax_bias is subtracted from the parallax (DR4 tentative_parallax_bias).
Prints: astrometric mass for a dark companion (from a0, parallax, P), spectroscopic mass (from K1, P, e, i) when K1 is given,
and the ratio a0/a1 of the photocentre orbit to the primary's orbit implied by K1."""
import sys, numpy as np, pandas as pd
f, sid, st = sys.argv[1], int(sys.argv[2]), sys.argv[3]
normal = sys.argv[4].startswith('n')  # 'n0.751 0.015' = normal(mean, sigma); '0.90 1.15' = uniform(lo, hi)
m1lo, m1hi = float(sys.argv[4].lstrip('n')), float(sys.argv[5])
bias = float(sys.argv[6]) if len(sys.argv) > 6 else 0.0
lim = float(sys.argv[7]) if len(sys.argv) > 7 else 1.4
d = pd.read_csv(f); r = d[(d.source_id == sid) & (d.solution_type == st)].iloc[0]
rng = np.random.default_rng(1); N = 200000
g = lambda k: rng.normal(r[k], r[k + '_error'], N)
P, e, a0, plx = g('period'), np.clip(g('eccentricity'), 0, 0.99), g('semi_major_axis'), g('parallax') - bias
inc = np.radians(g('inclination')); M1 = rng.normal(m1lo, m1hi, N) if normal else rng.uniform(m1lo, m1hi, N)
def solve(fm, s3):  # M2^3 s3 / (M1+M2)^2 = fm
    M2 = np.full(N, 1.0)
    for _ in range(200): M2 = np.cbrt(fm * (M1 + M2) ** 2 / s3)
    return M2
q = lambda x: '%.4g (%.4g-%.4g)' % tuple(np.percentile(x, [50, 16, 84]))
print(f'{sid} {st}: P {r.period:.4f} d, e {r.eccentricity:.3f}, i {r.inclination:.1f} deg, a0 {r.semi_major_axis:.3f} mas, parallax {r.parallax:.3f} - ({bias}) mas')
fa = (a0 / plx) ** 3 / (P / 365.25) ** 2
Ma = solve(fa, 1.0)
print(f'  astrometric mass function {np.median(fa):.4g} Msun; M2 (dark companion) = {q(Ma)} Msun = {np.median(Ma)*1047.57:.1f} MJ; P(M2 > {lim}) = {np.mean(Ma > lim):.3f}')
if np.isfinite(r.get('semi_amplitude_primary', np.nan)):
    K = g('semi_amplitude_primary')
    fs = 1.036149e-7 * K ** 3 * P * (1 - e ** 2) ** 1.5
    Ms = solve(fs, np.sin(inc) ** 3)
    a1 = K * P * 86400 * np.sqrt(1 - e ** 2) / (2 * np.pi * 1.495978707e8) / np.abs(np.sin(inc)) * plx
    print(f'  spectroscopic mass function {np.median(fs):.4g} Msun; M2 (K1, i) = {q(Ms)} Msun = {np.median(Ms)*1047.57:.1f} MJ; P(M2 > {lim}) = {np.mean(Ms > lim):.3f}')
    print(f'  a0/a1 = {np.median(a0/a1):.3f} +- {np.std(a0/a1):.3f}')
