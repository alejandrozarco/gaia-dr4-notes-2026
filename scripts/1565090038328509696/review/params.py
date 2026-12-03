"""SpT/Teff/Lbol from published polynomials: Dupuy & Liu 2012 Table 14 (arXiv:1201.2465) and
Filippazzo et al. 2015 Table 10 (arXiv:1508.01767). Coefficients transcribed from the downloaded PDFs (dl/papers)."""
import numpy as np
P = lambda c, x: sum(ci * x**i for i, ci in enumerate(c))
plx, eplx = 40.66439, 0.16809
dm = 5*np.log10(1000/plx) - 5
app = dict(J=14.033, H=13.380, K=12.733); eapp = dict(J=0.004, H=0.003, K=0.003)
M = {b: app[b]-dm for b in app}
# DL12 Table 14 (SpT: M6=6, L0=10, T0=20), MKO
DL = dict(J=[-2.83129e1, 1.63986e1, -2.74405, 2.32771e-1, -1.03332e-2, 2.27641e-4, -1.94920e-6],
          H=[-2.97306e1, 1.69138e1, -2.85705, 2.45209e-1, -1.10960e-2, 2.51601e-4, -2.24083e-6],
          K=[-1.52200e1, 1.01248e1, -1.63930, 1.35177e-1, -5.84342e-3, 1.25731e-4, -1.04935e-6])
DLrms = dict(J=0.39, H=0.38, K=0.40)
DL_SpT_of_K = [2.61198e3, -1.20348e3, 2.28908e2, -2.30427e1, 1.29813, -3.87650e-2, 4.78483e-4]
g = np.arange(6, 16.001, 0.01)
def nm(x):
    s = 'M' if x < 10 else 'L'; return f'{s}{x-6+6-(0 if x<10 else 10)+ (0 if x>=10 else 0):.1f}'
def lab(x): return (f'M{x:.1f}' if x < 10 else f'L{x-10:.1f}')
out = []
print(f'dm={dm:.3f}  M_J={M["J"]:.3f} M_H={M["H"]:.3f} M_K={M["K"]:.3f} (MKO)')
print('DL12 Table 14 inversions (abs mag vs SpT, restricted M6-L6 branch):')
for b in 'JHK':
    mg = P(DL[b], g)
    def inv(m):
        i = np.argmin(abs(mg - m)); return g[i]
    s0, s1, s2 = inv(M[b]), inv(M[b]-DLrms[b]), inv(M[b]+DLrms[b])
    print(f'  M_{b}: SpT {lab(s0)}  (+-rms {DLrms[b]} mag -> {lab(s1)} .. {lab(s2)})')
    out.append((f'DL12 M_{b}_MKO', s0, s1, s2))
s = P(DL_SpT_of_K, M['K']); print(f'  DL12 SpT(M_K_MKO) direct: {lab(s)} +- 1.08 subtypes')
out.append(('DL12 SpT(M_K)', s, s-1.08, s+1.08))

# Filippazzo 2015 Table 10 (SpT 6=M6, 10=L0)
F_TeffSpT = [4.747e3, -7.005e2, 1.155e2, -1.191e1, 6.318e-1, -1.606e-2, 1.546e-4]   # rms 113 K
F_TeffMH = [-6.108e4, 2.491e4, -3.690e3, 2.625e2, -9.131, 1.252e-1]               # rms 29 K, 9.4<MH<18.1
F_TeffMH_Y = [-5.977e4, 2.348e4, -3.215e3, 1.904e2, -4.167]                          # young, rms 60 K
F_BCJ = [8.842, -2.862, 4.566e-1, -3.437e-2, 1.200e-3, -1.555e-5]                     # rms 0.163, J 2MASS
F_BCK = [6.815, -1.508, 2.204e-1, -1.462e-2, 4.549e-4, -5.474e-6]                     # rms 0.243, Ks 2MASS
F_Lbol = [2.787, -2.310, 3.727e-1, -3.207e-2, 1.449e-3, -3.220e-5, 2.736e-7]          # rms 0.133 dex
# MKO -> 2MASS (F15 Table 10)
J2 = -0.5415 + 1.054*M['J']; H2 = 0.1167 + 0.9887*M['H']; K2 = 0.2521 + 0.979*M['K']
print(f'F15 MKO->2MASS: M_J2={J2:.2f} M_H2={H2:.2f} M_Ks2={K2:.2f}')
for lbl, mh in [('MH (MKO)', M['H']), ('MH (2MASS conv)', H2)]:
    t = P(F_TeffMH, mh); ty = P(F_TeffMH_Y, mh)
    # propagate: abs-mag error is tiny; dominated by rms 29 K; add dT/dMH * 0.1 mag systematic (deblend/spike) as separate number
    dTdM = (P(F_TeffMH, mh+0.05) - P(F_TeffMH, mh-0.05))/0.1
    print(f'  F15 Teff_FLD({lbl}={mh:.2f}) = {t:.0f} K (rms 29 K; dT/dMH={dTdM:.0f} K/mag); YNG relation {ty:.0f} K')
out.append(('F15 Teff(MH)', P(F_TeffMH, M['H']), np.nan, np.nan))
for sp in [20.0-10+0.5*np.arange(0, 7)]:
    pass
print('  F15 Teff(SpT) field: ' + ', '.join(f'{lab(x)}:{P(F_TeffSpT, x):.0f}K' for x in [9, 10, 10.5, 11, 11.5, 12, 12.5, 13]))
for sp in [10.5, 11.0, 11.5, 12.0]:
    bcj = P(F_BCJ, sp); bck = P(F_BCK, sp)
    Lj = -(J2 + bcj - 4.74)/2.5; Lk = -(K2 + bck - 4.74)/2.5
    print(f'  SpT {lab(sp)}: BC_J={bcj:.2f} -> logL={Lj:.3f}; BC_K={bck:.2f} -> logL={Lk:.3f}; F15 Lbol(SpT)={P(F_Lbol, sp):.3f}')
import csv
with open('work/review/spt_from_published_polys.csv', 'w') as f:
    w = csv.writer(f); w.writerow(['relation', 'spt_num_M6eq6', 'lo', 'hi']); [w.writerow(r) for r in out]
