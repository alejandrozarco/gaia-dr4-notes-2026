import sys, numpy as np, pandas as pd
R = 'work/review'
sys.path.insert(0, R + '/code')
from vz import read_tsv, num, spt_num
V = R + '/dl/viz/'

# target
plx, eplx = 40.66439, 0.16809
dm = 5*np.log10(1000/plx) - 5
edm = 5/np.log(10)*eplx/plx
T = dict(J=14.033, H=13.380, K=12.733)
eT = dict(J=0.004, H=0.003, K=0.003)
MT = {b: T[b]-dm for b in T}
print(f'distance modulus {dm:.3f} +- {edm:.3f}; M_J {MT["J"]:.2f} M_H {MT["H"]:.2f} M_K {MT["K"]:.2f}')
print(f'colours J-H {T["J"]-T["H"]:.2f} H-K {T["H"]-T["K"]:.2f} J-K {T["J"]-T["K"]:.2f}')

# ---------------- DL12 empirical sequence (MKO) ----------------
d = read_tsv(V + 'dl12_plxphot.tsv')
for c in ['plx', 'e_plx', 'Jmag', 'Hmag', 'Kmag', 'e_Jmag', 'M', 'f_Jmag', 'f_Hmag', 'f_Kmag', 'J2mag', 'K2mag']:
    d[c] = num(d[c])
d['spt_o'] = d.SpTopt.map(spt_num); d['spt_n'] = d.SpTnir.map(spt_num)
d['spt'] = d.spt_o.fillna(d.spt_n)   # optical preferred for M/L (DL12 convention)
good = (d.Notes.str.strip() == '') & (d.M != 2) & (d.plx/d.e_plx > 10)
d = d[good].copy()
d['dm'] = 5*np.log10(1000/d.plx) - 5
for b in 'JHK':
    d['M'+b] = d[b+'mag'] - d.dm
rows = []
print('\nDL12 field single objects (Notes empty, M!=2, plx/err>10), optical SpT preferred; MKO abs mags')
print(' SpT   N   M_J med (rms)    M_H med        M_K med       J-K med')
for s in np.arange(18, 25.5, 0.5):
    m = (d.spt >= s-0.25) & (d.spt < s+0.25)
    if m.sum() < 1: continue
    x = d[m]
    r = dict(spt=s, n=int(m.sum()))
    for b in 'JHK':
        v = x['M'+b].dropna(); r['M'+b] = v.median(); r['s'+b] = v.std() if len(v) > 1 else np.nan
    r['JK'] = (x.Jmag-x.Kmag).median()
    rows.append(r)
    print(f' {s:4.1f} {r["n"]:3d}  {r["MJ"]:6.2f} ({r["sJ"]:.2f})  {r["MH"]:6.2f} ({r["sH"]:.2f})  {r["MK"]:6.2f} ({r["sK"]:.2f})  {r["JK"]:.2f}')
seq = pd.DataFrame(rows); seq.to_csv(R + '/dl12_empirical_sequence.csv', index=False)

# Fit low-order polynomial to DL12 points M7-L8 (own fit to the DL12 data, not DL12 Table 14 coefficients)
fit = d[(d.spt >= 16) & (d.spt <= 28)]
print('\nPolynomial (deg 3) fit to DL12 single-object data, spt 16-28:')
sol = {}
for b in 'JHK':
    f = fit.dropna(subset=['M'+b])
    p = np.polyfit(f.spt, f['M'+b], 3); res = f['M'+b] - np.polyval(p, f.spt)
    rms = np.std(res)
    grid = np.arange(16, 28.01, 0.05); mg = np.polyval(p, grid)
    # SpT at which polynomial equals target abs mag; uncertainty from rms scatter
    best = grid[np.argmin(abs(mg - MT[b]))]
    lo = grid[np.argmin(abs(mg - (MT[b]-rms)))]; hi = grid[np.argmin(abs(mg - (MT[b]+rms)))]
    sol[b] = (best, lo, hi, rms)
    print(f' M_{b}: N={len(f)} rms={rms:.2f} -> SpT {best:.1f} (range {lo:.1f}-{hi:.1f})  [20=L0]')

# ---------------- K21 20-pc census (MKO J,K) ----------------
k = read_tsv(V + 'k21_a1.tsv')
for c in ['SpAd', 'plx', 'e_plx', 'JMKO', 'KMKO', 'Hmag', 'Jmag', 'Ksmag']:
    k[c] = num(k[c])
k = k[(k.N.str.strip() == '')] if 'N' in k else k   # N: M/S/Y notes (multiple/subdwarf/young)
k['dm'] = 5*np.log10(1000/k.plx) - 5
k['MJ'] = k.JMKO - k.dm; k['MK'] = k.KMKO - k.dm
print('\nK21 Table A1 (20 pc census; N note empty), SpAd: 0=L0; MKO J/K')
for s in np.arange(-1, 4.5, 0.5):
    m = (k.SpAd >= s-0.25) & (k.SpAd < s+0.25)
    x = k[m]
    if len(x) == 0: continue
    print(f' L{s:+.1f}  N={len(x):3d}  M_J med {x.MJ.median():.2f} (sd {x.MJ.std():.2f})  M_K med {x.MK.median():.2f} (sd {x.MK.std():.2f})  J-K {(x.JMKO-x.KMKO).median():.2f}')
fitk = k[(k.SpAd >= -4) & (k.SpAd <= 8)]
for b in 'JK':
    f = fitk.dropna(subset=['M'+b])
    p = np.polyfit(f.SpAd, f['M'+b], 3); rms = np.std(f['M'+b] - np.polyval(p, f.SpAd))
    grid = np.arange(-4, 8.01, 0.05); mg = np.polyval(p, grid)
    best = grid[np.argmin(abs(mg - MT[b]))]; lo = grid[np.argmin(abs(mg-(MT[b]-rms)))]; hi = grid[np.argmin(abs(mg-(MT[b]+rms)))]
    print(f' K21 fit M_{b}: N={len(f)} rms {rms:.2f} -> L{best:.1f} (L{lo:.1f} to L{hi:.1f})')
k.to_csv(R + '/k21_used.csv', index=False)
