"""mast_get.py - download SPOC 2-min LC files (and DV reports list) for TIC 318606698 into data/tess_raw."""
import sys, warnings; warnings.filterwarnings('ignore')
from astroquery.mast import Observations
D = sys.argv[1]
obs = Observations.query_criteria(obs_collection='TESS', target_name='318606698', provenance_name='SPOC', t_exptime=120)
pr = Observations.get_product_list(obs)
for r in pr:
    if 'dv' in r['productFilename'] or 'tce' in r['productFilename'].lower(): print('DV/TCE product:', r['productFilename'])
lc = Observations.filter_products(pr, productSubGroupDescription='LC')
print(len(lc), 'LC files'); m = Observations.download_products(lc, download_dir=f'{D}/data/tess_raw', flat=True)
print(m['Local Path', 'Status'])
