# Convention tests on all DR4 data (own implementation).
#  1. single-star 5p fit; AL design w = da* sin psi + dd cos psi + plx * pf  vs. alternatives
#  2. catalogue orbit subtracted, 5p fit: conventions (classical / swapped / flipped) x Tp reference (J2016.0 / J2017.5 / J2010.0)
#  3. linear fit 5p + 4 Thiele-Innes coefficients at the catalogue (P, e, Tp): compare with the catalogue-derived constants
#  4. scan of Tp over one period with the linear fit: where is the chi2 minimum?
import sys, os, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from vdata import load, JD2016, JD2017_5, JD_ORIGIN, jyear
from vcore import wlsq, five_p_row, ti_from_campbell, photocentre, along_scan, XY, D2R
from vcat import orbit_row

o = orbit_row()
ccd, trs = load()
JIT = o['jitter']
w8 = [1.0 / (c['s'] ** 2 + JIT ** 2) for c in ccd]
y = [c['w'] for c in ccd]
TREF = JD2017_5
cosd = math.cos(o['dec'] * D2R)
ra0, dec0 = trs[0]['ra0'], trs[0]['dec0']
cat_off = ((o['ra'] - ra0) * cosd * 3.6e6, (o['dec'] - dec0) * 3.6e6)
print('reference point', ra0, dec0, '; catalogue (DR4 orbital solution) position minus reference point at J2017.5: '
      'dRA* %.3f +- %.3f, dDec %.3f +- %.3f mas' % (cat_off[0], o['ra_error'], cat_off[1], o['dec_error']))
print('used CCD observations: %d (catalogue astrometric_n_good_obs_al %d, n_obs %d)' % (len(ccd), o['n_good'], o['n_obs']))


def fmt5(x, cov):
    e = [math.sqrt(cov[i][i]) for i in range(5)]
    return ('off (%.2f, %.2f)  pmra %.3f+-%.3f  pmdec %.3f+-%.3f  plx %.3f+-%.3f' %
            (x[0], x[1], x[2], e[2], x[3], e[3], x[4], e[4]))


def zcat(x):
    return ((x[4] - o['parallax']) / o['parallax_error'], (x[2] - o['pmra']) / o['pmra_error'],
            (x[3] - o['pmdec']) / o['pmdec_error'])


print('\n== 1. single-star 5p fits (no orbit), weights 1/(sigma^2+jit^2), jit = %.3f' % JIT)
variants = {
    'w = da* sin psi + dd cos psi + plx*pf (adopted)': lambda c: five_p_row(c['t'], c['psi'], c['pf'], TREF),
    'w = da* cos psi + dd sin psi + plx*pf (swapped axes)': lambda c: [r for r in (lambda R: [R[1], R[0], R[3], R[2], R[4]])(five_p_row(c['t'], c['psi'], c['pf'], TREF))],
    'adopted but plx * (-pf)': lambda c: (lambda R: R[:4] + [-R[4]])(five_p_row(c['t'], c['psi'], c['pf'], TREF)),
}
for name, fn in variants.items():
    x, cov, res, chi2 = wlsq([fn(c) for c in ccd], y, w8)
    print('  %-55s %s chi2 %.1f' % (name, fmt5(x, cov), chi2))
x, cov, res, chi2 = wlsq([five_p_row(c['t'], c['psi'], c['pf'], TREF) for c in ccd], y, [1 / c['s'] ** 2 for c in ccd])
print('  adopted, weights 1/sigma^2 (note 7 single-star check): %s chi2 %.1f' % (fmt5(x, cov), chi2))

print('\n== 2. catalogue orbit subtracted, 5p fit (z = (fit - catalogue)/catalogue error for plx, pmra, pmdec)')
A, B, F, G = ti_from_campbell(o['a0'], o['inc'], o['omega'], o['Omega'])
print('  catalogue Thiele-Innes (classical formulae): A %.3f B %.3f F %.3f G %.3f' % (A, B, F, G))
results = {}
for conv in ['classical', 'swapped', 'flipped']:
    for tpname, tpref in [('J2016.0', JD2016), ('J2017.5', JD2017_5), ('J2010.0', JD_ORIGIN)]:
        el = dict(P=o['P'], e=o['e'], Tp_abs=tpref + o['Tp'], A=A, B=B, F=F, G=G)
        yy = []
        for c in ccd:
            da, dd = photocentre(c['t'], el, conv)
            yy.append(c['w'] - along_scan(da, dd, c['psi']))
        x, cov, res, chi2 = wlsq([five_p_row(c['t'], c['psi'], c['pf'], TREF) for c in ccd], yy, w8)
        z = zcat(x)
        results[(conv, tpname)] = (x, chi2)
        print('  %-9s Tp rel. %s: %s chi2 %.1f  z(plx,pmra,pmdec) = %+.2f %+.2f %+.2f  off-cat (%.2f, %.2f)' %
              (conv, tpname, fmt5(x, cov), chi2, z[0], z[1], z[2], x[0] - cat_off[0], x[1] - cat_off[1]))

print('\n== 3. linear fit: 5p + coefficients of [X sin psi, Y sin psi, X cos psi, Y cos psi] at catalogue P, e, Tp')
for tpname, tpref in [('J2016.0', JD2016), ('J2017.5', JD2017_5)]:
    rows = []
    for c in ccd:
        X, Y = XY(c['t'], o['P'], o['e'], tpref + o['Tp'])
        s, co = math.sin(c['psi'] * D2R), math.cos(c['psi'] * D2R)
        rows.append(five_p_row(c['t'], c['psi'], c['pf'], TREF) + [X * s, Y * s, X * co, Y * co])
    x, cov, res, chi2 = wlsq(rows, y, w8)
    e = [math.sqrt(cov[i][i]) for i in range(9)]
    print('  Tp rel. %s: chi2 %.1f; 5p: %s' % (tpname, chi2, fmt5(x, cov)))
    print('     fitted coef on X sin, Y sin, X cos, Y cos: %.2f+-%.2f %.2f+-%.2f %.2f+-%.2f %.2f+-%.2f' %
          (x[5], e[5], x[6], e[6], x[7], e[7], x[8], e[8]))
    print('     classical expects (B, G, A, F) = (%.2f, %.2f, %.2f, %.2f); swapped expects (A, F, B, G) = (%.2f, %.2f, %.2f, %.2f)'
          % (B, G, A, F, A, F, B, G))

print('\n== 4. Tp scan (linear TI fit at catalogue P, e), chi2 vs absolute Tp')
best = None
scan = []
for k in range(0, 952, 4):
    Tp_abs = 2457000.0 + k
    rows = []
    for c in ccd:
        X, Y = XY(c['t'], o['P'], o['e'], Tp_abs)
        s, co = math.sin(c['psi'] * D2R), math.cos(c['psi'] * D2R)
        rows.append(five_p_row(c['t'], c['psi'], c['pf'], TREF) + [X * s, Y * s, X * co, Y * co])
    x, cov, res, chi2 = wlsq(rows, y, w8)
    scan.append((Tp_abs, chi2))
    if best is None or chi2 < best[1]:
        best = (Tp_abs, chi2)
print('  best Tp_abs %.1f (JD), chi2 %.1f' % best)
for name, ref in [('J2016.0', JD2016), ('J2017.5', JD2017_5)]:
    Tabs = ref + o['Tp']
    # fold into the scan range
    while Tabs < 2457000: Tabs += o['P']
    while Tabs >= 2457000 + o['P']: Tabs -= o['P']
    print('  catalogue Tp %.2f rel. %s -> JD %.1f (folded into scan range), i.e. %.1f d from the scan minimum (Tp error %.1f d)' %
          (o['Tp'], name, Tabs, Tabs - best[0], o['Tp_error']))
