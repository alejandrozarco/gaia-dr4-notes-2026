"""visibility.py RESULTS.json OUT.csv : highest altitude of GJ 1001BC in a dark sky (Sun below -12 deg) from Paranal, and the hours above 30 deg,
night by night, with the predicted separation (elements of the main fit in file 08). No refraction. Needs numpy and astropy."""
import sys, os, json, csv, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fit_orbit import orbit
from astropy.time import Time
from astropy.coordinates import EarthLocation, SkyCoord, AltAz, get_sun
import astropy.units as u
from astropy.utils import iers
iers.conf.auto_download = False
iers.conf.auto_max_age = None
iers.conf.iers_degraded_accuracy = 'ignore'
r = json.load(open(sys.argv[1]))['main']
L = EarthLocation.from_geodetic(-70.4045 * u.deg, -24.6268 * u.deg, 2648 * u.m)
s = SkyCoord(1.1522 * u.deg, -40.7468 * u.deg)
O = []
el = (r['P'], r['T'], r['e'], *np.radians([r['i'], r['node'], r['omega']]), r['a'])
for m in range(61679, 62059, 2):
    t = Time(m + 4.67 / 24, format='mjd') + np.arange(-0.5, 0.5, 1 / 480) * u.day
    f = AltAz(obstime=t, location=L)
    a = s.transform_to(f).alt.deg
    k = get_sun(t).transform_to(f).alt.deg < -12
    q = float(np.hypot(*orbit(el, np.array([m + 0.2])))[0])
    O.append((t[len(t) // 2].isot[:10], round(float(a[k].max()), 1), round(float(((a > 30) & k).sum() / 20), 1), round(q, 1)))
w = csv.writer(open(sys.argv[2], 'w'), lineterminator='\n')
w.writerow(('night_of_ut', 'max_altitude_dark_deg', 'hours_above_30deg_dark', 'predicted_sep_mas'))
w.writerows(O)
b = [o for o in O if o[1] < 30]
print('below 30 deg in the dark from', b[0][0], 'to', b[-1][0], 'lowest', min(b, key=lambda o: o[1]))
c = [o for o in O if o[2] < 1]
print('less than one hour above 30 deg from', c[0][0], 'to', c[-1][0])
