"""Convert apparent 5-sigma limits to mass limits at 0.3/0.414/0.5 Gyr with ATMO2020 CEQ (MKO) and BHAC15 (UKIDSS). usage: masslim.py F tag plx"""
import sys, glob, re, numpy as np, pandas as pd
F, T, plx = sys.argv[1], sys.argv[2], float(sys.argv[3])
D = 'work/review/dl'
dm = 5*np.log10(1000/plx) - 5
tr = {}
for f in glob.glob(D + '/atmo/x/evolutionary_tracks/ATMO_CEQ/MKO_WISE_IRAC/*_ATMO_CEQ_vega.txt'):
    a = np.loadtxt(f, comments='#'); tr[a[0, 0]] = a
ms = np.array(sorted(tr))
def atmo(age):
    v = []
    for m in ms:
        a = tr[m]; v.append([np.interp(np.log10(age), np.log10(a[:, 1]), a[:, j]) for j in (2, 7, 8, 9)])  # Teff, J, H, K
    return np.array(v)
def read_bhac(path):
    blocks = {}; age = None
    for l in open(path):
        m = re.match(r'!\s+t \(Gyr\) =\s+([\d.]+)', l)
        if m: age = float(m.group(1)); blocks[age] = []; continue
        l = l.strip()
        if age is not None and l and not l.startswith('!'): blocks[age].append([float(x) for x in l.split()])
    return {a: np.array(v) for a, v in blocks.items()}
bh = read_bhac(D + '/bhac15/BHAC15_iso.ukidss'); bages = np.array(sorted(bh))
def bhac(age):
    # interpolate in log age between bracketing isochrones on common mass grid
    i = np.searchsorted(bages, age); a0, a1 = bages[i-1], bages[i]
    m = np.intersect1d(bh[a0][:, 0], bh[a1][:, 0]); w = (np.log10(age)-np.log10(a0))/(np.log10(a1)-np.log10(a0))
    g = lambda A, c: np.interp(m, A[:, 0], A[:, c])
    return m, np.c_[[(1-w)*g(bh[a0], c)+w*g(bh[a1], c) for c in (1, 8, 9, 10)]].T  # Teff, J, H, K
def mlim(mass, absmag, lim_abs):
    # smallest mass such that every heavier grid mass is brighter than the limit (handles non-monotonic J)
    o = np.argsort(mass); m, q = mass[o], absmag[o]
    faint = np.where(q > lim_abs)[0]
    if len(faint) == 0: return m[0], '<='
    k = faint.max()
    if k == len(m)-1: return np.nan, '>grid'
    # linear interpolation between m[k] (faint) and m[k+1] (bright)
    return float(np.interp(lim_abs, [q[k+1], q[k]], [m[k+1], m[k]])), ''
L = pd.read_csv(f'{F}/{T}_limits_5sigma.csv')
rows = []
for _, r in L.iterrows():
    band = r.band[0]; col = {'J': 1, 'H': 2, 'K': 3}[band]
    for lab, lim in [('med', r.lim_med), ('p20', r.lim_p20)]:
        rec = dict(band=r.band, ann=r.ann, which=lab, lim_app=lim, lim_abs=round(lim-dm, 2))
        for age in (0.3, 0.414, 0.5):
            A = atmo(age); m, how = mlim(ms, A[:, col], lim-dm); rec[f'ATMO_{age}'] = (round(m*1047.6, 1) if np.isfinite(m) else np.nan)
            teff = np.interp(m, ms, A[:, 0]) if np.isfinite(m) else np.nan; rec[f'Teff_ATMO_{age}'] = round(teff) if np.isfinite(teff) else np.nan
            bm, B = bhac(age); m2, how2 = mlim(bm, B[:, col], lim-dm); rec[f'BHAC_{age}'] = (round(m2*1047.6, 1) if np.isfinite(m2) else f'{how2}')
        rows.append(rec)
O = pd.DataFrame(rows); pd.set_option('display.width', 250); pd.set_option('display.max_rows', 200)
print(f'distance modulus {dm:.3f}; masses in Jupiter masses (1 Msun = 1047.6 MJup); BHAC15 grid lower edge 0.01 Msun')
print(O.to_string(index=False)); O.to_csv(f'{F}/{T}_mass_limits.csv', index=False)
