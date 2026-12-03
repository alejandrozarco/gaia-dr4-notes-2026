"""Mass from BHAC15 isochrones (UKIDSS ~MKO JHK; GAIA G) and ATMO2020 CEQ tracks (MKO), ages 0.3-0.5 Gyr (+0.53/0.625 check)."""
import numpy as np, re, glob, os, csv
R = 'work/review'
D = R + '/dl'
plx = 40.66439; dm = 5*np.log10(1000/plx) - 5
obs = dict(J=14.033-dm, H=13.380-dm, K=12.733-dm, G=19.105-dm, logL=-3.73, Teff=2125.)
# uncertainties used to bracket (1 sigma): logL +-0.05 dex (BC spread + rms), Teff +-60 K (F15 29 K rms + 0.1 mag H sys)
err = dict(J=0.10, H=0.10, K=0.10, G=0.05, logL=0.05, Teff=60.)

def read_bhac(path):
    blocks = {}; age = None; cols = None
    for l in open(path):
        m = re.match(r'!\s+t \(Gyr\) =\s+([\d.]+)', l)
        if m: age = float(m.group(1)); blocks[age] = []; continue
        l = l.strip()
        if l.startswith('! M/Ms'): cols = l[1:].split(); continue
        if age is not None and l and not l.startswith('!'):
            blocks[age].append([float(x) for x in l.split()])
    return {a: (cols, np.array(v)) for a, v in blocks.items()}

bu = read_bhac(D + '/bhac15/BHAC15_iso.ukidss'); bg = read_bhac(D + '/bhac15/BHAC15_iso.GAIA')

def inv(mass, q, target):
    # q monotonic in mass over the BD range -> interpolate mass at target
    o = np.argsort(q); return np.interp(target, q[o], mass[o], left=np.nan, right=np.nan)

rows = []
print('BHAC15 (Baraffe+2015) isochrones:')
for age in [0.3, 0.4, 0.5, 0.625]:
    cu, au = bu[age]; cg, ag = bg[age]
    sel = au[:, 0] <= 0.1; m = au[sel, 0]
    Q = dict(Teff=au[sel, 1], logL=au[sel, 2], J=au[sel, cu.index('Mj')], H=au[sel, cu.index('Mh')], K=au[sel, cu.index('Mk')])
    sg = ag[:, 0] <= 0.1; Q_G = ag[sg, cg.index('G')]
    out = {}
    for k in ['logL', 'Teff', 'J', 'H', 'K']:
        q = Q[k]
        lo, hi = obs[k]-err[k], obs[k]+err[k]
        ms = [inv(m, q, x) for x in (obs[k], lo, hi)]
        out[k] = ms
    out['G'] = [inv(ag[sg, 0], Q_G, x) for x in (obs['G'], obs['G']-err['G'], obs['G']+err['G'])]
    li = au[sel, 5]
    s = '  t=%.3f Gyr: ' % age + '  '.join(f'{k}:{v[0]:.4f}[{np.nanmin(v[1:]):.4f}-{np.nanmax(v[1:]):.4f}]' for k, v in out.items())
    print(s)
    # Li depletion at the logL-derived mass
    mL = out['logL'][0]
    print(f'      Li/Li0 at M(logL)={mL:.4f}: {np.interp(mL, m, li):.3f}; grid Li/Li0: ' + ', '.join(f'{a:.3f}:{b:.3f}' for a, b in zip(m, li) if 0.04 <= a <= 0.08))
    for k, v in out.items(): rows.append(['BHAC15', age, k, *v])

print('\nATMO2020 CEQ tracks (Phillips+2020; grid tops out at 0.075 Msun; README: validity Teff<2000 K):')
files = glob.glob(D + '/atmo/x/evolutionary_tracks/ATMO_CEQ/MKO_WISE_IRAC/*_ATMO_CEQ_vega.txt')
tr = {}
for f in files:
    a = np.loadtxt(f, comments='#'); tr[a[0, 0]] = a
masses = np.array(sorted(tr))
for age in [0.3, 0.4, 0.5, 0.53]:
    vals = []
    for mm in masses:
        a = tr[mm]; t = a[:, 1]
        v = [np.interp(np.log10(age), np.log10(t), a[:, j]) for j in (2, 3, 7, 8, 9)]
        vals.append(v)
    vals = np.array(vals)
    Q = dict(Teff=vals[:, 0], logL=vals[:, 1], J=vals[:, 2], H=vals[:, 3], K=vals[:, 4])
    out = {}
    for k, q in Q.items():
        out[k] = [inv(masses, q, x) for x in (obs[k], obs[k]-err[k], obs[k]+err[k])]
    i75 = np.argmax(masses)
    print(f'  t={age} Gyr: ' + '  '.join(f'{k}:{v[0]:.4f}[{np.nanmin(v[1:]):.4f}-{np.nanmax(v[1:]):.4f}]' for k, v in out.items())
          + f'   (0.075 Msun: Teff {vals[i75,0]:.0f} logL {vals[i75,1]:.2f} MJ {vals[i75,2]:.2f}; 0.060: Teff {vals[masses==0.06][0,0]:.0f} logL {vals[masses==0.06][0,1]:.2f})')
    for k, v in out.items(): rows.append(['ATMO2020_CEQ', age, k, *v])
print('\n(nan = outside grid; observed: ' + ', '.join(f'{k}={v:.2f}' for k, v in obs.items()) + ')')
with open(R + '/mass_interp.csv', 'w') as f:
    w = csv.writer(f); w.writerow(['grid', 'age_gyr', 'observable', 'mass_msun', 'mass_at_obs_minus_err', 'mass_at_obs_plus_err']); w.writerows(rows)
