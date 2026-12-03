"""Mass at the Ursa Major group age 414 +- 23 Myr for log L/Lsun = -3.73 +- 0.10 (BHAC15 and ATMO 2020 CEQ), and over 300-500 Myr.
Arg: review/dl folder with bhac15/BHAC15_iso.ukidss and atmo/x/evolutionary_tracks/ATMO_CEQ/MKO_WISE_IRAC/. Prints a CSV."""
import sys, re, glob
import numpy as np
D = sys.argv[1]
def read_bhac(path):
    b = {}; age = None
    for l in open(path):
        m = re.match(r'\s*!\s+t \(Gyr\) =\s+([\d.]+)', l)
        if m: age = float(m.group(1)); b[age] = []; continue
        l = l.strip()
        if age is not None and l and not l.startswith('!'): b[age].append([float(x) for x in l.split()])
    return {a: np.array(v) for a, v in b.items()}
bu = read_bhac(D + '/bhac15/BHAC15_iso.ukidss'); ages = np.array(sorted(bu))
tr = {}
for f in glob.glob(D + '/atmo/x/evolutionary_tracks/ATMO_CEQ/MKO_WISE_IRAC/*_ATMO_CEQ_vega.txt'):
    a = np.loadtxt(f); tr[a[0, 0]] = a
ms = np.array(sorted(tr))
def inv(m, q, x):
    o = np.argsort(q); return float(np.interp(x, q[o], m[o], left=np.nan, right=np.nan))
def bhac(age, logL):
    # mass at each tabulated age, then interpolate in log age
    vals = []
    for a in ages:
        t = bu[a]; s = t[:, 0] <= 0.1; vals.append(inv(t[s, 0], t[s, 2], logL))
    return float(np.interp(np.log10(age), np.log10(ages), vals))
def atmo(age, logL):
    L = np.array([np.interp(np.log10(age), np.log10(tr[m][:, 1]), tr[m][:, 3]) for m in ms])
    return inv(ms, L, logL)
print("grid,age_gyr,logL,mass_msun,mass_mjup")
for name, f in (("BHAC15", bhac), ("ATMO2020_CEQ", atmo)):
    for age in (0.300, 0.391, 0.414, 0.437, 0.500):
        for lL in (-3.83, -3.73, -3.63):
            m = f(age, lL); print(f"{name},{age:.3f},{lL:.2f},{m:.4f},{m*1047.57:.1f}")
