"""vizier_all.py - all-VizieR 5" cone (J2000 position of 2MASS J22101326-7146064) via the CfA mirror; list matched tables."""
import sys, warnings; warnings.filterwarnings('ignore')
from astroquery.vizier import Vizier
from astropy.coordinates import SkyCoord; import astropy.units as u
D = sys.argv[1]; V = Vizier(columns=['_RAJ2000'], row_limit=5, timeout=600); V.VIZIER_SERVER = 'vizier.cfa.harvard.edu'
res = V.query_region(SkyCoord(332.5552, -71.7684, unit='deg'), radius=5*u.arcsec)
with open(f'{D}/data/vizier/all_cone5as.txt', 'w') as f:
    for k in res.keys():
        s = f"{k}\t{len(res[k])}\t{(res[k].meta.get('description') or '')[:120]}"; print(s); f.write(s + '\n')
print(len(res), 'tables')
