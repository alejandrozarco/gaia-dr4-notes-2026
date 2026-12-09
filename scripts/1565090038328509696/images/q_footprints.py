import sys, os, json; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import dl
# MAST CAOM: all missions within 3'
req = {'service': 'Mast.Caom.Cone', 'params': {'ra': 201.30792, 'dec': 54.99695, 'radius': 0.05}, 'format': 'json', 'pagesize': 2000, 'page': 1}
import requests, urllib.parse
t = dl.get('https://mast.stsci.edu/api/v0/invoke', 'q/mast_caom_cone_3arcmin.json', params={'request': json.dumps(req)}, text=True, timeout=300)
if t:
    d = json.loads(t); rows = d.get('data', [])
    from collections import Counter
    print('MAST rows', len(rows), Counter((r.get('obs_collection'), r.get('instrument_name'), r.get('dataproduct_type')) for r in rows).most_common(30))
    for r in rows:
        if r.get('obs_collection') in ('HST', 'JWST', 'HLA', 'HLSP'): print(r.get('obs_collection'), r.get('instrument_name'), r.get('filters'), r.get('t_min'), r.get('s_ra'), r.get('s_dec'), r.get('target_name'), r.get('dataRights'))
# ZTF science image metadata (IRSA IBE)
for prod in ['sci', 'ref']:
    t = dl.get(f'https://irsa.ipac.caltech.edu/ibe/search/ztf/products/{prod}', f'q/ztf_{prod}_search.tbl', params={'POS': '201.30792,54.99695', 'ct': 'csv'}, text=True, timeout=300)
    if t: L = t.splitlines(); print(prod, len(L) - 1, L[0][:300]); print(L[1][:300] if len(L) > 1 else '')
