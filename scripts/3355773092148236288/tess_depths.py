"""Depth and width of the 9.1-d pair's eclipses in the TESS full-frame images: the third, short reading of the note.

python tess_depths.py FOLDER --fetch                 gets the eight cut-outs (13 x 13 pixels, about 180 MB) from MAST (TESScut) into FOLDER
python tess_depths.py FOLDER [--out table.csv]       measures them

Light = sum of the pixels that hang together with the star, less the median of the faint quarter of the pixels in each image. Each eclipse:
parabola times one minus a bell-shaped dip with free depth, middle, width and shape (soft-L1 fit within 0.55 d of the expected middle).
Needs numpy, scipy and astropy."""
import csv, io, os, sys, urllib.request, zipfile
import numpy as np
from astropy.io import fits
from scipy.ndimage import label
from scipy.optimize import least_squares

RA, DEC, PERIOD = 99.82067, 13.68599, 9.100553         # period: Czavalinga et al. 2023
SECTORS = [6, 43, 44, 45, 71, 72, 87, 111]
URL = 'https://mast.stsci.edu/tesscut/api/v0.1/astrocut?ra=%.5f&dec=%.5f&y=13&x=13&sector=%d'


def path(folder, s):
    return os.path.join(folder, 'cutout_s%04d.fits' % s)


def fetch(folder):
    os.makedirs(folder, exist_ok=True)
    for s in SECTORS:
        if not os.path.exists(path(folder, s)):
            z = zipfile.ZipFile(io.BytesIO(urllib.request.urlopen(URL % (RA, DEC, s), timeout=600).read()))
            open(path(folder, s), 'wb').write(z.read(z.namelist()[0]))
            print('sector', s, 'done', flush=True)


def light(folder, s):
    """times (BJD - 2457000), light of the star (electrons/s), number of pixels"""
    with fits.open(path(folder, s)) as h:
        a = h[1].data
        q, t, F = a['QUALITY'], a['TIME'].astype(float), a['FLUX'].astype(float)
    ok = (q == 0) & np.isfinite(t) & np.isfinite(F).all((1, 2))
    t, F = t[ok], F[ok]
    m = np.median(F, 0)
    F = F - np.median(F[:, m <= np.percentile(m, 25)], 1)[:, None, None]
    m = np.median(F, 0)
    parts, _ = label(m > .004 * m.max())
    c = np.unravel_index(np.argmax(m[4:9, 4:9]), (5, 5))
    star = parts == parts[c[0] + 4, c[1] + 4]
    return t, F[:, star].sum(1), int(star.sum())


def fit(t, f, middle):
    """-> depth, its error, shift of the middle (d), full width at half depth (d), scatter; None if the eclipse is not well covered"""
    k = abs(t - middle) < .55
    x, y = t[k] - middle, f[k] / np.median(f[k]) if k.any() else 0
    if k.sum() < 30 or (x < 0).sum() < 10 or (x > 0).sum() < 10 or (abs(x) < .05).sum() < 2:
        return None
    model = lambda p: (p[0] + p[1] * x + p[2] * x * x) * (1 - p[3] * np.exp(-.5 * (abs(x - p[4]) / p[5]) ** p[6]))
    low, high = [.9, -.2, -.5, -.02, -.12, .02, 1.5], [1.1, .2, .5, .3, .12, .12, 3]
    runs = [least_squares(lambda p: model(p) - y, [1, 0, 0, .01, 0, w, 2], bounds=(low, high), x_scale=[1, .1, .1, .01, .05, .05, 1],
                          loss='soft_l1', f_scale=3e-4) for w in (.04, .07)]
    r = min(runs, key=lambda q: q.cost)
    p = r.x
    cov = np.linalg.pinv(r.jac.T @ r.jac) * (1.4826 * np.median(abs(model(p) - y))) ** 2
    return p[3], np.sqrt(cov[3, 3]), p[4], 2 * p[5] * (2 * np.log(2)) ** (1 / p[6]), np.std(model(p) - y)


def main(folder, out=None):
    data = {s: light(folder, s) for s in SECTORS}
    t, f, _ = data[6]
    first = t[np.argmin(np.where(abs(t - np.median(t)) < 9, f / np.median(f), 9))]          # lowest point of sector 6: an eclipse A
    rows = []
    for s in SECTORS:
        t, f, n = data[s]
        print('sector %d: %d images, %d pixels, median light %.0f electrons/s' % (s, len(t), n, np.median(f)))
        for k in range(int(2 * (t[0] - first) / PERIOD) - 1, int(2 * (t[-1] - first) / PERIOD) + 2):
            middle = first + k * PERIOD / 2
            r = fit(t, f, middle) if s != 6 or t[0] < middle < t[-1] else None
            if r:
                rows.append((s, 'AB'[k % 2], '%.3f' % (middle + r[2]), '%.3f' % (1e3 * r[0]), '%.3f' % (1e3 * r[1]), '%.4f' % r[3], '%.0f' % (1e6 * r[4])))
                print('  eclipse %s at %s: depth %s +- %s parts per thousand, width %s d, scatter %s ppm' % rows[-1][1:])
    print('median of each season (parts per thousand; width in d):')
    for name, group in (('2018/19', [6]), ('2021', [43, 44, 45]), ('2023', [71, 72]), ('2024/25', [87]), ('2026', [111])):
        a = {k: [float(r[3]) for r in rows if r[0] in group and r[1] == k] for k in 'AB'}
        print('  %-8s A %.2f  B %.2f  width %.3f' % (name, np.median(a['A']), np.median(a['B']), np.median([float(r[5]) for r in rows if r[0] in group])))
    if out:
        with open(out, 'w', newline='') as o:
            o.write('# HD 47451: third, short reading of the TESS images (tess_depths.py), one line for each eclipse of the pair. Errors are formal\n')
            w = csv.writer(o, lineterminator='\n')
            w.writerow(['sector', 'kind', 'middle_BTJD', 'depth_ppt', 'error_ppt', 'width_half_depth_d', 'scatter_ppm'])
            w.writerows(rows)


if __name__ == '__main__':
    if '--fetch' in sys.argv:
        fetch(sys.argv[1])
    else:
        main(sys.argv[1], sys.argv[sys.argv.index('--out') + 1] if '--out' in sys.argv else None)
