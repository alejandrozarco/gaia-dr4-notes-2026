"""Works out the model columns of the data files again from the parameters and prints the largest difference from the files.

python predictions.py ../../data/3355773092148236288
Checked: model_depth_vs_year.csv (best fits), dates2027_eclipses.csv, dates2027_outer.csv, velocities2027.csv, dr4_velocities.csv (model columns).
Not made here: the ranges (lowest, highest), which come from the random walks of the second code."""
import csv, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import three_body as B

DATA = sys.argv[1]
FITS = B.load(os.path.join(DATA, 'model_best_fits.json'))
WAYS = ('tilt29', 'tilt150')


def table(name):
    with open(os.path.join(DATA, name), encoding='utf-8') as f:
        return list(csv.DictReader(l for l in f if l[0] != '#'))


def column(rows, name, f=float):
    return np.array([f(r[name]) for r in rows])


rows = table('model_depth_vs_year.csv')
y = column(rows, 'year')
for w in WAYS:
    c = B.conjunctions(FITS[w], -15100., 5200.)[:, 0]
    c = c[~B.near_outer(FITS[w], c)]
    X, yc = B.seen(FITS[w], c), B.year(c)
    for band in ('TESS', 'V'):
        l = B.losses(FITS[w], X, band)
        m = np.array([100 * l[abs(yc - u) < .13].mean() for u in y])
        print('model_depth_vs_year.csv %s %s: largest difference %.4f per cent of the light' % (w, band, abs(m - column(rows, '%s_%s_best' % (band, w))).max()))

rows = table('dates2027_eclipses.csv')
t = column(rows, 'BJD_TDB') - 2457000
for w in WAYS:
    c = B.conjunctions(FITS[w], 4395., 4510.)[:, 0]
    j = [abs(c - u).argmin() for u in t]
    d = 1e3 * B.losses(FITS[w], B.seen(FITS[w], c), 'TESS')[j]
    print('dates2027_eclipses.csv %s: time %.1f min, depth %.3f parts per thousand' % (w, 1440 * abs(c[j] - t).max(), abs(d - column(rows, 'depth_ppt_' + w)).max()))

rows = table('dates2027_outer.csv')
for w in WAYS:
    q = [r for r in rows if 'tilt' + r['tilt_deg'] == w]
    m = [d for a, b, _ in B.OUTER for d in B.outer_eclipses(FITS[w], a, b)]
    assert len(m) == len(q) and all(B.calendar(d[0]) == r['deepest'] for d, r in zip(m, q))
    print('dates2027_outer.csv %s: %d dips, same times, loss %.1f per cent' % (w, len(q), max(abs(100 * d[3] - float(r['loss_percent_V'])) for d, r in zip(m, q))))

STAR = {'star_B': 2, 'star_A': 5, 'giant': 8}
rows = table('velocities2027.csv')
t = column(rows, 'BJD') - 2457000
for w in WAYS:
    V = B.seen(FITS[w], t, True)[1] * B.AUD
    print('velocities2027.csv %s: %.1f km/s' % (w, max(abs(V[:, k] - column(rows, '%s_%s' % (n, w))).max() for n, k in STAR.items())))

rows = table('dr4_velocities.csv')
V = B.seen(FITS['tilt29'], column(rows, 'BTJD'), True)[1] * B.AUD
print('dr4_velocities.csv tilt29: %.2f km/s' % max(abs(V[:, k] - column(rows, n + '_model')).max() for n, k in STAR.items()))
for n, k in STAR.items():
    print('   %s: measured minus model %.1f km/s (scatter)' % (n, np.std(column(rows, n) - V[:, k])))
