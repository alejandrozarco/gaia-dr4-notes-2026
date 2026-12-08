"""trends_and_timing.py: trends and timing of the TOI-124 eclipses with the 2020-2021 QLP sectors (note 8 update of 2026-12-08),
from the data files of this note. Gives the numbers of data file 11, parts (i) and (ii); writes work/trends_and_timing.txt (work/trends_and_timing_fits.txt
with --fits).

Reads data/4656539225192186112/{01_gaia_dr4_nss_two_body_orbit.csv, 02_gaia_dr4_nss_masses.csv, 05_tess_per_sector_fits.json,
06_tess_per_sector_depths.csv, 09_tess_qlp_per_sector_2020_2021.csv, 10_tess_ffi_cadence_check.csv}. Run from the repository root.
(i) Trends over 31 two-minute (05, 06; PDC) and 12 QLP 600-s sectors (09; errors there already include the factor f):
    weighted linear fit (t0 = 2022.0) against the best single step (step epoch scanned in steps of 0.01 yr between the
    first and last sector); weighted means of the 2020-2021, 2018-2019 and 2023 sectors; chi2 of the 12 new points against
    the line fitted to the 2-min data alone. Errors are not rescaled here.
    Cadence check (10): f from the pooled chi2 of the QLP 30-min - 2-min differences (T14 and depth, sectors 1, 3-13);
    median T14 differences and weighted mean depth ratios of the full-frame and 2-min fits of the same sectors (ratio error
    scaled by sqrt(chi2/dof) when > 1).
(ii) Timing: the fit of make_figure.py / data file 07 (offset = c0 + c1 (t - t_mean) + s dt_A(t), errors floored at 0.3 min,
    s error scaled by sqrt(chi2/dof) when > 1); the 12 QLP mid-times against its prediction with and without the orbit term
    (model errors added), and the fit of all 43 sectors.
With --fits, files 09 and 10 are replaced by the unrounded values from the fits of measure_ffi.py (work/data/meas/, through
ffi_tables.tables(); needs the TESS light curves); it gives the same numbers as the data files apart from the 200-s PDCSAP
depth ratio (1.005 instead of 1.006; not quoted in data file 11)."""
import os, sys, json, numpy as np, pandas as pd
from scipy.stats import chi2 as C2

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
DD = os.path.join(ROOT, 'data', '4656539225192186112')
REF = 2457936.875                    # J2017.5 (TCB), reference of DR4 t_periastron
C_AU_MIN = 499.004784 / 60           # light time for 1 au, minutes
out = []
def P(s=''): print(s); out.append(s)

S = pd.DataFrame(json.load(open(os.path.join(DD, '05_tess_per_sector_fits.json')))['pdc']['sectors']); S['T14_e'] = (S.T14_hi - S.T14_lo) / 2
Dp = pd.read_csv(os.path.join(DD, '06_tess_per_sector_depths.csv')); Dp = Dp[Dp.flux == 'pdc'][['sector', 'dep', 'dep_e']]
O = S.merge(Dp, on='sector')
FITS = '--fits' in sys.argv[1:]
if FITS:
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import ffi_tables
    fq, N, F = ffi_tables.tables()
else:
    N = pd.read_csv(os.path.join(DD, '09_tess_qlp_per_sector_2020_2021.csv'))
    F = pd.read_csv(os.path.join(DD, '10_tess_ffi_cadence_check.csv'))

def lin(x, y, e):
    W = 1 / e**2; A = np.vstack([np.ones_like(x), x - 2022.0]).T
    c = np.linalg.solve(A.T @ (A * W[:, None]), A.T @ (W * y)); return float(np.sum(W * (y - A @ c)**2)), c
def step(x, y, e):
    W = 1 / e**2; best = (np.inf, None)
    for ts in np.arange(x.min() + 0.01, x.max() + 1e-9, 0.01):
        m = x < ts
        if m.sum() == 0 or (~m).sum() == 0: continue
        a = np.sum(W[m] * y[m]) / np.sum(W[m]); b = np.sum(W[~m] * y[~m]) / np.sum(W[~m])
        ch = float(np.sum(W * (y - np.where(m, a, b))**2))
        if ch < best[0]: best = (ch, round(float(ts), 2))
    return best
def wmean(y, e): w = 1 / e**2; return np.sum(w * y) / np.sum(w), 1 / np.sqrt(np.sum(w))

P('TOI-124 (TIC 29831208): trends and timing with the 2020-2021 QLP sectors (data files 05, 06 and %s; scripts/4656539225192186112/trends_and_timing.py)' % (
    'the unrounded fits behind 09 and 10 (--fits, f = %.3f)' % fq if FITS else '09, 10'))
P(); P('(i) TRENDS, %d two-minute sectors (05-06) + %d QLP 600-s sectors (%s)' % (len(O), len(N), 'unrounded, errors x f' if FITS else '09; errors as given there'))
for q, lab, u, y0, e0, yn, en, fmt in (
        ('T14', 'T14:  ', 'min', O.T14.values, O.T14_e.values, N.T14_min.values, N.T14_err_min.values, '%.2f'),
        ('dep', 'depth:', 'ppt', O.dep.values * 1e3, O.dep_e.values * 1e3, N.depth_ppt.values, N.depth_err_ppt.values, '%.2f')):
    x0, xn = O.year.values, N.year.values
    x, y, e = np.r_[x0, xn], np.r_[y0, yn], np.r_[e0, en]
    cl, c = lin(x, y, e); cs, ts = step(x, y, e)
    P(('  %s linear chi2 %.1f/%d, slope %.3f %s/yr, value at 2022.0 ' + fmt + ' %s;  single step (best epoch %.2f): chi2 %.1f/%d') % (
        lab, cl, len(x) - 2, c[1], u, c[0], u, ts, cs, len(x) - 3))
    mn, emn = wmean(yn, en); ep = np.sum(xn / en**2) / np.sum(1 / en**2)
    m19 = x0 < 2020; m23 = (x0 > 2022.9) & (x0 < 2024)
    P('         2020-2021 weighted mean %.2f +- %.2f %s (epoch %.2f); 2018-2019 mean %.2f, 2023 mean %.2f %s' % (
        mn, emn, u, ep, wmean(y0[m19], e0[m19])[0], wmean(y0[m23], e0[m23])[0], u))
    cl0, c0 = lin(x0, y0, e0); ch = float(np.sum(((yn - (c0[0] + c0[1] * (xn - 2022.0))) / en)**2))
    P(('         12 new points against the line fitted to the 2-min data alone (slope %.3f, value at 2022.0 ' + fmt + '): chi2 %.1f (p %.2f)') % (
        c0[1], c0[0], ch, C2.sf(ch, len(yn))))

P(); P('  Cadence check (data file 10), full-frame fits against the 2-min fits of the same sectors')
Y1 = F[F.ffi_cadence_s == 1800]; Y5 = F[F.ffi_cadence_s == 200]
def chis(f):
    return sum(float(np.sum(((Y1[a] - Y1[b]) / np.sqrt(Y1[eb]**2 + (f * Y1[ea])**2))**2))
               for a, ea, b, eb in (('T14_qlp', 'T14_qlp_err', 'T14_2min', 'T14_2min_err'), ('depth_qlp_ppt', 'depth_qlp_err', 'depth_2min_ppt', 'depth_2min_err')))
n = 2 * len(Y1); lo, hi = 1.0, 20.0
for _ in range(100):
    mid = (lo + hi) / 2; lo, hi = (mid, hi) if chis(mid) > n else (lo, mid)
P('    error factor of the QLP errors (pooled chi2 of %d differences = %d): f = %.3f (chi2 %.1f at f = 1)' % (n, n, (lo + hi) / 2, chis(1.0)))
def ratio(a, ea, b, eb):
    r = a / b; e = r * np.sqrt((ea / a)**2 + (eb / b)**2); w = 1 / e**2; m = np.sum(w * r) / np.sum(w); chi = np.sum(w * (r - m)**2)
    return m, np.sqrt(max(1, chi / (len(r) - 1)) / np.sum(w))
for D, lab, sides in ((Y1, '30-min (sectors %s)' % ','.join(map(str, Y1.sector)), (('qlp', 'QLP'), ('tessspoc_sap', 'TESS-SPOC SAP'), ('tessspoc_pdc', 'TESS-SPOC PDCSAP'))),
                      (Y5, '200-s (sectors %s)' % ','.join(map(str, Y5.sector)), (('tessspoc_sap', 'TESS-SPOC SAP'), ('tessspoc_pdc', 'TESS-SPOC PDCSAP')))):
    P('    %s:' % lab)
    for sfx, nm in sides:
        d = np.median(D['T14_' + sfx] - D.T14_2min)
        m, em = ratio(D['depth_%s_ppt' % sfx].values, D['depth_%s_err' % sfx].values, D.depth_2min_ppt.values, D.depth_2min_err.values)
        P('      %-17s T14 median difference %+.2f min; depth ratio %.3f +- %.3f' % (nm, d, m, em))

# ---- (ii) timing
orb = pd.read_csv(os.path.join(DD, '01_gaia_dr4_nss_two_body_orbit.csv'), dtype={'source_id': str})
mas = pd.read_csv(os.path.join(DD, '02_gaia_dr4_nss_masses.csv'), dtype={'source_id': str})
m1, m2 = float(mas.m1.iloc[0]), float(mas.m2.iloc[0])
sb = orb[orb.solution_type == 'SB1'].iloc[0]
Po, ecc, w, K = sb.period, sb.eccentricity, np.radians(sb.arg_periastron), sb.semi_amplitude_primary
Tp = REF + sb.t_periastron
a1sini = K * 86400 * Po * np.sqrt(1 - ecc**2) / (2 * np.pi) / 1.495978707e8   # au
def kepler(M, e):
    E = M.copy()
    for _ in range(60): E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    return E
def dtA(jd):
    M = 2 * np.pi * (((np.asarray(jd, float) - Tp) / Po) % 1); E = kepler(M, ecc)
    nu = 2 * np.arctan2(np.sqrt(1 + ecc) * np.sin(E / 2), np.sqrt(1 - ecc) * np.cos(E / 2))
    return a1sini * C_AU_MIN * ((1 - ecc**2) / (1 + ecc * np.cos(nu)) * np.sin(nu + w) + ecc * np.sin(w))
def yr2jd(yr): return 2451545.0 + (np.asarray(yr, float) - 2000) * 365.25      # as in make_figure.py
def wls(X, y, wt):
    A = X * np.sqrt(wt)[:, None]; c, *_ = np.linalg.lstsq(A, y * np.sqrt(wt), rcond=None)
    return c, np.linalg.inv(A.T @ A), float(np.sum(wt * (y - X @ c)**2))
def fit(yr, off, eo):
    jd = yr2jd(yr); wt = 1 / eo**2; tm = jd.mean()
    X0 = np.vstack([np.ones_like(jd), (jd - tm) / 365.25]).T; X1 = np.column_stack([X0, dtA(jd)])
    c0, V0, chi0 = wls(X0, off, wt); c1, V1, chi1 = wls(X1, off, wt); n = len(off)
    return dict(n=n, tm=tm, c0=c0, V0=V0 * max(1, chi0 / (n - 2)), chi0=chi0, c1=c1, V1=V1 * max(1, chi1 / (n - 3)), chi1=chi1)
def predict(Fi, yr, orbit=True):
    jd = yr2jd(yr); X = np.vstack([np.ones_like(jd), (jd - Fi['tm']) / 365.25]).T
    if orbit: X = np.column_stack([X, dtA(jd)]); c, V = Fi['c1'], Fi['V1']
    else: c, V = Fi['c0'], Fi['V0']
    return X @ c, np.sqrt(np.einsum('ij,jk,ik->i', X, V, X))
Sg = S[S.tc_offset_err_min.notna() & ~S.edge_b.astype(bool)]
y2, o2, e2 = Sg.year.values, Sg.tc_offset_min.values, np.maximum(Sg.tc_offset_err_min.values, 0.3)
yn, on, en = N.year.values, N.tc_offset_min.values, np.maximum(N.tc_offset_err_min.values, 0.3)
F0 = fit(y2, o2, e2)
P(); P('(ii) TIMING (light-travel delay of the bright star from the DR4 SB1 orbit, scale s)')
P('  2-min fit (data file 07): %d sectors, s = %.3f +- %.3f, chi2 %.1f/%d with the orbit term, %.1f/%d without' % (
    F0['n'], F0['c1'][2], np.sqrt(F0['V1'][2, 2]), F0['chi1'], F0['n'] - 3, F0['chi0'], F0['n'] - 2))
pa, ea = predict(F0, yn); pb, eb = predict(F0, yn, orbit=False)
ca = float(np.sum((on - pa)**2 / (en**2 + ea**2))); cb = float(np.sum((on - pb)**2 / (en**2 + eb**2)))
P('  %d new mid-times against the prediction of the 2-min fit (model errors added): chi2 %.1f/%d with the orbit term (p %.2f), %.1f/%d with a linear ephemeris only (p %.3f)' % (
    len(on), ca, len(on), C2.sf(ca, len(on)), cb, len(on), C2.sf(cb, len(on))))
F1 = fit(np.r_[y2, yn], np.r_[o2, on], np.r_[e2, en])
P('  All %d sectors: s = %.3f +- %.3f, chi2 %.1f/%d with the orbit term, %.1f/%d without (2-min only: s = %.3f +- %.3f; -m1/m2 from nss_masses = %.3f)' % (
    F1['n'], F1['c1'][2], np.sqrt(F1['V1'][2, 2]), F1['chi1'], F1['n'] - 3, F1['chi0'], F1['n'] - 2, F0['c1'][2], np.sqrt(F0['V1'][2, 2]), -m1 / m2))
os.makedirs('work', exist_ok=True)
fn = 'work/trends_and_timing%s.txt' % ('_fits' if FITS else '')
open(fn, 'w').write('\n'.join(out) + '\n'); print('wrote ' + fn)
