import sys, io, pandas as pd
import requests  # the original run used a logged-in archive session; these public tables are also served without a login
_s = None
def q(adql, out=None):
    global _s
    if _s is None:
        _s = requests.Session()
    r = _s.post('https://gea.esac.esa.int/tap-server/tap/sync', data={'REQUEST': 'doQuery', 'LANG': 'ADQL', 'FORMAT': 'csv', 'QUERY': adql}, timeout=(20, 600))
    if r.status_code != 200:
        print('ERR', r.status_code, r.text[:800]); return None
    df = pd.read_csv(io.StringIO(r.text))
    if out: df.to_csv(out, index=False)
    return df
if __name__ == '__main__':
    print(q(sys.argv[1]).to_string())
