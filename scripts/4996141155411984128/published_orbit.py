"""published_orbit.py POSITIONS.csv
The preliminary orbit printed by Golimowski, Minniti, Henry & Ford (2007, IAU Symp. 240, 329) next to the positions of file 01.
For each position: predicted separation and angle of C, difference in angle after half-turns, and whether a half-turn is needed."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from fit_orbit import orbit, rows

P, T, e, i, node, omega, a = 4.0981, 2000.74, 0.0554, 54.27, 73.50, 325.20, 91.4  # yr, year, -, deg, deg, deg, mas
PLX_THEN, PLX_NOW = 76.86, 81.26  # parallax used in 2007 (Henry et al. 2006) and the one used in the note (mas)

elements = (P * 365.25, 51544.5 + (T - 2000) * 365.25, e, *np.radians([i, node, omega]), a)
print('date        measured        printed orbit   diff. of separation, of angle (mod 180)')
for r in rows(sys.argv[1]):
    t = float(r['mjd'])
    if t > 54100:  # the orbit was fitted to images to November 2005
        continue
    x, y = orbit(elements, np.array([t]))
    sep, pa = float(np.hypot(x, y)[0]), float(np.degrees(np.arctan2(x, y))[0]) % 360
    d = pa - float(r['pa_deg'])
    turned = abs((d + 180) % 360 - 180) > 90
    print('%s  %6.1f %6.1f   %6.1f %6.1f   %+6.1f mas %+5.1f deg  %s' % (r['date_ut'], float(r['sep_mas']), float(r['pa_deg']), sep, pa, sep - float(r['sep_mas']), (d + 90) % 180 - 90, 'half a turn' if turned else ''))
for p in (PLX_THEN, PLX_NOW):
    print('total mass with a parallax of %.2f mas: %.3f Msun' % (p, (a / p) ** 3 / P ** 2))
