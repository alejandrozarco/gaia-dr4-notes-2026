"""tap.py - run one ADQL query on ESA Gaia TAP. usage: tap.py out.csv 'ADQL'"""
import sys, io, time, pandas as pd
import requests  # the original run used a logged-in archive session; these public tables are also served without a login
s = requests.Session()
out, adql = sys.argv[1], sys.argv[2]
r = s.post('https://gea.esac.esa.int/tap-server/tap/sync', data={'REQUEST':'doQuery','LANG':'ADQL','FORMAT':'csv','QUERY':adql}, timeout=(20,300))
if r.status_code in (401,403) or b'login' in r.content[:500].lower() and b'<html' in r.content[:500].lower():
    print('HOLE: auth', r.status_code); sys.exit(2)
if r.status_code != 200: print('ERR', r.status_code, r.text[:600]); sys.exit(1)
open(out,'wb').write(r.content)
d = pd.read_csv(io.BytesIO(r.content)); print(out, d.shape)
