import sys, requests, json, pandas as pd, numpy as np
O, tag, ra, de, layer = sys.argv[1], sys.argv[2], float(sys.argv[3]), float(sys.argv[4]), sys.argv[5]
hw = 0.11; c = np.cos(np.radians(de))
r = requests.get(f'https://www.legacysurvey.org/viewer/{layer}/cat.json', params=dict(ralo=ra-hw/c, rahi=ra+hw/c, declo=de-hw, dechi=de+hw), timeout=300)
print(r.status_code, r.headers.get('content-type'), len(r.content))
j = r.json(); print(list(j.keys())[:20])
rd = j.get('rd'); n = len(rd) if rd else 0; print('n', n)
cols = {k: v for k, v in j.items() if isinstance(v, list) and len(v) == n}
d = pd.DataFrame(cols)
if 'rd' in d: d['ra'] = [x[0] for x in d.rd]; d['dec'] = [x[1] for x in d.rd]; d = d.drop(columns=['rd'])
d.to_csv(f'{O}/{tag}_{layer}_viewercat.csv', index=False); print(d.columns.tolist()); print(d.head(3).to_string())
