"""inner_pair.py - predicted a0/a1 if the massive companion were (a) one main-sequence star or (b) an inner pair of equal main-sequence
dwarfs of M2/2 each, vs the measured a0/a1. Photocentre: a0/a1 = 1 - beta/B, beta = f/(1+f),
B = M2/(M1+M2), f = G-band flux ratio. Dwarf M_G from mass by interpolation in a solar-metallicity main-sequence table (Pecaut & Mamajek
2013 V-band values, version 2022, shifted to G with G-V from the same table; approximate, +-0.3 mag scatter added for metallicity/age).
Usage: inner_pair.py G plx_corr plx_err A_G A_G_err M1 M1_err M2 M2_err a0a1 a0a1_err"""
import sys, numpy as np
G, plx, splx, AG, sAG, M1, sM1, M2, sM2, r, sr = map(float, sys.argv[1:12])
# mass [Msun] -> M_G [mag], approximate main-sequence relation (MS dwarfs, solar metallicity)
mt = np.array([0.50, 0.60, 0.70, 0.78, 0.85, 0.92, 1.00, 1.10, 1.25, 1.40, 1.60, 1.80, 2.00])
gt = np.array([8.10, 7.30, 6.60, 6.10, 5.70, 5.25, 4.75, 4.30, 3.75, 3.30, 2.70, 2.25, 1.80])
rng = np.random.default_rng(1); n = 200000
p = rng.normal(plx, splx, n); MGp = G - 5*np.log10(100/p) - rng.normal(AG, sAG, n)   # plx in mas
m1 = rng.normal(M1, sM1, n); m2 = rng.normal(M2, sM2, n); B = m2/(m1+m2); sc = rng.normal(0, 0.3, n)
def a0a1(MGc):
    f = 10**(-0.4*(MGc - MGp)); beta = f/(1+f); return 1 - beta/B, f
single, fs = a0a1(np.interp(m2, mt, gt) + sc)
pair, fp = a0a1(np.interp(m2/2, mt, gt) + sc - 2.5*np.log10(2))
q = lambda x: f'{np.median(x):.3f} ({np.percentile(x,16):.3f}-{np.percentile(x,84):.3f})'
print(f'primary M_G {q(MGp)}')
print(f'(a) single MS companion: flux ratio {q(fs)}, predicted a0/a1 {q(single)}, measured {r} +- {sr} -> {(r-np.median(single))/np.hypot(sr, np.std(single)):.1f} sigma')
print(f'(b) inner pair 2 x M2/2:  flux ratio {q(fp)}, predicted a0/a1 {q(pair)}, measured {r} +- {sr} -> {(r-np.median(pair))/np.hypot(sr, np.std(pair)):.1f} sigma')
