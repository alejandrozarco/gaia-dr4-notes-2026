"""known_check2.py - SIMBAD bibliography (harvard mirror), VizieR 5" via CfA mirror, NEA retry with generic UA. Target 6383229053001389312 only."""
import sys, warnings, requests
warnings.filterwarnings('ignore')
D = sys.argv[1]; out = open(f'{D}/data/known_check2.txt', 'w')
def log(*a):
    s = ' '.join(str(x) for x in a); print(s); out.write(s + '\n'); out.flush()
S = 'https://simbad.harvard.edu/simbad/sim-tap/sync'
q = lambda adql: requests.post(S, data={'REQUEST':'doQuery','LANG':'ADQL','FORMAT':'csv','QUERY':adql}, timeout=60).text
log(q("SELECT r.bibcode, r.title FROM has_ref AS h JOIN ref AS r ON r.oidbib=h.oidbibref WHERE h.oidref=10221873"))
log(q("SELECT * FROM mesDistance WHERE oidref=10221873"))
log(q("SELECT * FROM mesVelocities WHERE oidref=10221873"))
log(q("SELECT * FROM mesSpT WHERE oidref=10221873"))
from astroquery.vizier import Vizier
from astropy.coordinates import SkyCoord; import astropy.units as u
for srv in ['vizier.cfa.harvard.edu', 'vizier.cds.unistra.fr']:
    try:
        V = Vizier(columns=['**'], row_limit=20, timeout=120); V.VIZIER_SERVER = srv
        for lab, c in [('Gaia2016', SkyCoord(332.5629276, -71.7693856, unit='deg')), ('J2000', SkyCoord(332.5550, -71.7684, unit='deg'))]:
            res = V.query_region(c, radius=5*u.arcsec)
            log(f'== VizieR {srv} {lab}: {len(res)} tables')
            for k in res.keys(): log(k, len(res[k]), '|', (res[k].meta.get('description') or '')[:110])
        break
    except Exception as e: log('VizieR HOLE', srv, type(e).__name__, str(e)[:200])
for tab in ['ps', 'toi', 'stellarhosts']:
    try:
        adql = f"select * from {tab} where contains(point('icrs',ra,dec),circle('icrs',332.559,-71.7688,0.01))=1"
        r = requests.get('https://exoplanetarchive.ipac.caltech.edu/TAP/sync', params={'query': adql, 'format': 'csv'}, headers={'User-Agent': 'python-requests'}, timeout=90)
        log('NEA', tab, r.status_code, r.text[:300] if r.status_code == 200 else '(blocked page)')
    except Exception as e: log('NEA HOLE', tab, type(e).__name__)
