"""Eclipse times of TIC 407212972 in TESS sectors 123 and 124 (17 Oct to 13 Dec 2027) from data files 03 and 05.
usage: predict.py OUT.tsv     (writes the table; the public one is predictions_2027.tsv)"""
import os, sys, json, numpy as np
from astropy.time import Time
from astropy.coordinates import SkyCoord, EarthLocation
from astropy.utils import iers
iers.conf.auto_download = False; iers.conf.auto_max_age = None; iers.conf.iers_degraded_accuracy = 'warn'
import orbit
R = json.load(open(os.path.join(orbit.DATA, '05_delay_fit.json'))); X, V, P0, T0 = np.array(R['x']), np.array(R['V']), R['P0'], R['TREF']; DIP = R['dip_phase']
SECT = ((123, 2461695.5, 2461724.5), (124, 2461724.5, 2461753.55))      # planned dates, tesswcs pointing table

def shift(t, x, o=orbit.DPAC): return x[0] + x[1] * (t - 2400) / 1000 - x[2] * orbit.z(t, o)      # s
def times(k, which, x=X, o=orbit.DPAC):
    base = T0 + P0 * (k + DIP[which]); t = base.copy()
    for _ in range(8): t = base + shift(t, x, o) / 86400
    return t
def error_min(t):      # fit error, orbit error from the scatter between orbits with the fit redone, 0.5 min for the place of the faintest point
    A = np.c_[np.ones(len(t)), (t - 2400) / 1000, -orbit.z(t)]; e1 = np.sqrt(np.einsum('ij,jk,ik->i', A, V, A))
    d = np.genfromtxt(os.path.join(orbit.DATA, '03_time_shifts.tsv'), names=True); s = np.hypot(d['error_s'], R['extra_scatter_s']); T = []
    for o in orbit.draws(300, np.random.default_rng(8)):
        B = np.c_[np.ones(len(d)), (d['BTJD_mean'] - 2400) / 1000, -orbit.z(d['BTJD_mean'], o)]; x = np.linalg.lstsq(B / s[:, None], d['shift_s'] / s, rcond=None)[0]; T.append(shift(t, x, o))
    return np.sqrt(e1 ** 2 + np.std(T, 0) ** 2 + 30 ** 2) / 60

if __name__ == '__main__':
    a, b = 2461406.5 - 2457000, 2461771.5 - 2457000; k = np.arange(int((a - T0) / P0) - 2, int((b - T0) / P0) + 3); rows = []
    for w, name in ((0, 'deeper'), (1, 'shallower')):
        t = times(k, w); g = (t >= a) & (t < b); rows += [(u, name) for u in t[g]]
    rows.sort(); t = np.array([r[0] for r in rows]); e = error_min(t)
    # mean clock of the pair: the clock it would keep without the outer orbit, T = T0 + P E (E whole: deeper dip, E + half: shallower dip)
    b = X[1] / 1000 / 86400; Pm = P0 / (1 - b); Tm = (T0 + P0 * DIP[0] + X[0] / 86400 - b * 2400) / (1 - b) + 2457000; dT = np.sqrt(V[0, 0]); late = -X[2] * orbit.z(t) / 60
    clock = 'BJD_TDB %.4f + %.7f E' % (Tm, Pm); print('mean clock of the pair, deeper dip:', clock, ' (fit error of the start %.0f s)' % dT)
    U = Time(t + 2457000, format='jd', scale='tdb'); star = SkyCoord(6.51409, 71.62313, unit='deg'); ut = (U - U.light_travel_time(star, 'barycentric', location=EarthLocation.from_geocentric(0, 0, 0, unit='m'))).utc.iso
    n = 0
    with open(sys.argv[1], 'w') as f:
        f.write('# minutes_from_mean_clock: + late, - early, against %s (deeper dip; shallower dip half a period later)\n' % clock)
        f.write('BJD_TDB\tUTC_at_Earth\tdip\terror_min\tdepth_mmag_TESS\tminutes_from_mean_clock\tTESS_sector\n')
        for (u, name), i, v, y in zip(rows, ut, e, late):
            for sec, p, q in SECT:
                if p <= u + 2457000 < q: f.write('%.4f\t%s\t%s\t%.1f\t%.1f\t%+.1f\t%d\n' % (u + 2457000, i[:16], name, v, R['dip_mmag'][name == 'shallower'], y, sec)); n += 1
    m = t + 2457000 >= SECT[0][1]; m &= t + 2457000 < SECT[1][2]
    print(n, 'eclipses in sectors 123 and 124; error %.1f to %.1f min (whole year %.1f to %.1f); against the mean clock %+.1f to %+.1f min' % (e[m].min(), e[m].max(), e.min(), e.max(), late[m][0], late[m][-1]))
    i = np.argmax(-orbit.z(t)); j = np.argmin(-orbit.z(t)); ph = lambda u: ((u - orbit.T0G - orbit.DPAC['Tp']) / orbit.DPAC['P']) % 1
    print('orbit phase of the two sectors %.2f to %.2f; largest lateness of 2027 on %s (phase %.2f, +%.1f min), error of the times there %.1f min' % (ph(t[m].min()), ph(t[m].max()), ut[i][:10], ph(t[i]), -X[2] * orbit.z(t[i]) / 60, e[i]))
