"""known_check.py - SIMBAD (ids, otype, bibcount, otypes), VizieR 5" cone, NASA Exoplanet Archive 5" cone for 6383229053001389312 only."""
import sys, warnings, requests, pandas as pd, io
warnings.filterwarnings('ignore')
D = sys.argv[1]; RA, DEC = 332.5629276, -71.7693856   # J2016/2017 Gaia; SIMBAD J2000 offset ~ pm*17yr ~ 9.4"
out = open(f'{D}/data/known_check.txt', 'w')
def log(*a):
    s = ' '.join(str(x) for x in a); print(s); out.write(s + '\n'); out.flush()
# SIMBAD TAP: identify by Gaia DR3 id
for base in ['https://simbad.cds.unistra.fr/simbad/sim-tap/sync', 'https://simbad.harvard.edu/simbad/sim-tap/sync']:
    try:
        q = lambda adql: requests.post(base, data={'REQUEST':'doQuery','LANG':'ADQL','FORMAT':'csv','QUERY':adql}, timeout=60)
        r = q("SELECT b.oid, b.main_id, b.otype, b.nbref, b.ra, b.dec, b.sp_type, b.rvz_radvel FROM basic b JOIN ident i ON i.oidref=b.oid WHERE i.id='Gaia DR3 6383229053001389312'")
        log('SIMBAD', base, r.status_code); log(r.text.strip())
        if r.status_code != 200 or r.text.count('\n') < 1: continue
        oid = pd.read_csv(io.StringIO(r.text)).oid.iloc[0]
        for adql in [f"SELECT id FROM ident WHERE oidref={oid}", f"SELECT otype, origin FROM otypes WHERE oidref={oid}",
                     f"SELECT h.bibcode, r.title FROM has_ref h JOIN ref r ON r.oidref=h.oidref WHERE h.oidref={oid} ORDER BY h.bibcode",
                     f"SELECT main_id, otype, nbref, DISTANCE(POINT('ICRS',ra,dec),POINT('ICRS',332.5585,-71.7684))*3600 AS sep FROM basic WHERE CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',332.5585,-71.7684,0.0333))=1"]:
            rr = q(adql); log('--', adql[:70]); log(rr.text.strip())
        break
    except Exception as e: log('SIMBAD HOLE', base, type(e).__name__, e)
# VizieR 5" cone at Gaia epoch and at J2000 (pm-shifted)
try:
    from astroquery.vizier import Vizier
    from astropy.coordinates import SkyCoord; import astropy.units as u
    V = Vizier(columns=['*'], row_limit=50, timeout=120)
    for lab, c in [('Gaia2016', SkyCoord(RA, DEC, unit='deg')), ('J2000', SkyCoord(332.5585, -71.7684, unit='deg'))]:
        # J2000 approx: ra -= pmra*16/cos(dec)/3.6e6 deg ; dec -= pmdec*16/3.6e6
        res = V.query_region(c, radius=5*u.arcsec)
        log(f'== VizieR {lab}: {len(res)} tables')
        for k in res.keys():
            log(k, len(res[k]), V.get_catalog_metadata if False else '')
except Exception as e: log('VizieR HOLE', type(e).__name__, e)
# NASA Exoplanet Archive
try:
    for tab in ['ps', 'toi', 'stellarhosts']:
        adql = f"select * from {tab} where contains(point('icrs',ra,dec),circle('icrs',332.5605,-71.7689,0.01))=1"
        r = requests.get('https://exoplanetarchive.ipac.caltech.edu/TAP/sync', params={'query': adql, 'format': 'csv'}, timeout=90)
        log('NEA', tab, r.status_code, 'rows', max(r.text.strip().count('\n'), 0)); log(r.text[:600])
except Exception as e: log('NEA HOLE', type(e).__name__, e)
