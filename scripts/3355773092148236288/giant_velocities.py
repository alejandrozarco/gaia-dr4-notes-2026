"""Velocities of the giant from the 29 epoch RVS spectra of Gaia DR4, without any orbit put in: the third reading of the note.

python giant_velocities.py SPECTRA.fits --fetch                gets the spectra (236 kB) from the ESA Gaia archive (DataLink, no login)
python giant_velocities.py SPECTRA.fits [--out table.csv]      measures them

Each spectrum is matched with the shifted median of all spectra, in six rounds; then a sine is fitted at 700 periods from 150 to 2500 d, and
the same is done 300 times with the velocities in mixed order. The lines of the two other stars are not taken out here, so the velocities lean
towards the pair by a few km/s at some dates; the values in dr4_velocities.csv come from spectra taken apart. Needs numpy and astropy."""
import csv, sys, urllib.parse, urllib.request
import numpy as np
from astropy.io import fits

C = 299792.458
ARCHIVE = 'https://gea.esac.esa.int/data-server/data?'
ASK = {'RETRIEVAL_TYPE': 'EPOCH_SPECTRUM_RVS', 'FORMAT': 'fits', 'DATA_STRUCTURE': 'DATAMODEL_GAIA', 'VALID_DATA': 'false',
       'RELEASE': 'Gaia DR4', 'ID': '3355773092148236288'}


def velocities(path):
    a = fits.open(path)[1].data
    order = np.argsort(a['obs_time_rv'])
    t = a['obs_time_rv'][order].astype(float) - 1802.5                  # days since 2455197.5 -> BJD - 2457000
    F = np.array([np.asarray(a['flux'][i], float) for i in order])
    wave = 846 + .025 * np.arange(F.shape[1])                           # nm
    use, x, u = (wave > 847.5) & (wave < 869), np.log(wave), (wave - 858) / 11
    middle = np.nanmedian(F, 0)
    F = np.where(np.isfinite(F), F, middle)
    shift = lambda y, v: np.interp(x - v / C, x, y)

    def misfit(y, template, v):
        m = shift(template, v)[use]
        A = np.c_[m, m * u[use], m * u[use] ** 2]
        r = y[use] - A @ np.linalg.lstsq(A, y[use], rcond=None)[0]
        return (r * r).sum()

    template, v = middle.copy(), np.zeros(len(t))
    for turn in range(6):
        new = []
        for y, old in zip(F, v):
            g = np.arange(-40, 40.1, 1.) if turn == 0 else old + np.arange(-6, 6.1, 1.)
            q = np.array([misfit(y, template, k) for k in g])
            j = np.clip(q.argmin(), 1, len(g) - 2)
            new.append(g[j] + .5 * (q[j - 1] - q[j + 1]) / (q[j - 1] - 2 * q[j] + q[j + 1]))
        v = np.array(new)
        v -= v.mean()
        template = np.median([shift(y, -k) for y, k in zip(F, v)], 0)
    return t, v


def sine(P, t, v):
    A = np.c_[np.ones(len(t)), np.cos(2 * np.pi * t / P), np.sin(2 * np.pi * t / P)]
    z = np.linalg.lstsq(A, v, rcond=None)[0]
    return np.std(v - A @ z), np.hypot(z[1], z[2])


def main(path, out=None):
    t, v = velocities(path)
    periods = np.exp(np.linspace(np.log(150), np.log(2500), 700))
    s = np.array([sine(P, t, v)[0] for P in periods])
    i = s.argmin()
    print('best period %.0f d: scatter %.2f km/s, half range %.1f km/s' % (periods[i], s[i], sine(periods[i], t, v)[1]))
    print('at 688.07 d (Gaia orbit): scatter %.2f, half range %.1f km/s; without an orbit %.2f' % (*sine(688.07, t, v), v.std()))
    g = np.random.default_rng(1)
    q = np.array([min(sine(P, t, g.permutation(v))[0] for P in periods[::7]) for _ in range(300)])
    print('300 mixed orders: smallest scatter %.2f, middle %.2f km/s; as small as the real one: %d' % (q.min(), np.median(q), (q <= s[i]).sum()))
    if out:
        with open(out, 'w', newline='') as o:
            o.write('# HD 47451: third reading of the velocity of the giant (giant_velocities.py), km/s, + is away, mean taken off; the lines of the pair were not taken out. BTJD = BJD - 2457000\n')
            w = csv.writer(o, lineterminator='\n')
            w.writerow(['BTJD', 'giant'])
            w.writerows(('%.3f' % a, '%.2f' % b) for a, b in zip(t, v))


if __name__ == '__main__':
    if '--fetch' in sys.argv:
        open(sys.argv[1], 'wb').write(urllib.request.urlopen(ARCHIVE + urllib.parse.urlencode(ASK), timeout=600).read())
    else:
        main(sys.argv[1], sys.argv[sys.argv.index('--out') + 1] if '--out' in sys.argv else None)
