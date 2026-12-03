import sys, io, pandas as pd
import requests  # the original run used a logged-in archive session; these public tables are also served without a login
_s=None
def q(adql, out=None):
    global _s
    if _s is None:
        _s = requests.Session()
    r = _s.post('https://gea.esac.esa.int/tap-server/tap/sync', data={'REQUEST':'doQuery','LANG':'ADQL','FORMAT':'csv','QUERY':adql}, timeout=(20,300))
    if r.status_code in (401,403) or 'login' in r.url.lower():
        raise SystemExit(f'HOLE: ESA auth problem {r.status_code}')
    if r.status_code!=200:
        print('ERR', r.status_code, r.text[:1500]); return None
    df = pd.read_csv(io.StringIO(r.text))
    if out: df.to_csv(out, index=False)
    return df
