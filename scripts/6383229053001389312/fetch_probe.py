"""fetch_probe.py - one DataLink try per retrieval type (same request shape as fetch_epochs.py); saves body on success, prints status/text on failure."""
import io, os, re, sys, zipfile, time
import requests  # the original run used a logged-in archive session; these public tables are also served without a login
V, sid = sys.argv[1], '6383229053001389312'
s = requests.Session()
for rt in sys.argv[2:]:
    t0 = time.time()
    r = s.post('https://gea.esac.esa.int/data-server/data', data={'RETRIEVAL_TYPE': rt, 'ID': sid, 'RELEASE': 'Gaia DR4',
               'DATA_STRUCTURE': 'DATAMODEL_GAIA', 'FORMAT': 'votable', 'VALID_DATA': 'false'}, timeout=(20, 900))
    c = r.content; print(rt, r.status_code, len(c), f'{time.time()-t0:.0f}s')
    if r.status_code == 200 and len(c) > 200:
        d = os.path.join(V, 'data', sid, rt.lower()); os.makedirs(d, exist_ok=True)
        if c[:2] == b'PK':
            z = zipfile.ZipFile(io.BytesIO(c))
            for n in z.namelist(): open(os.path.join(d, os.path.basename(n)), 'wb').write(z.read(n)); print('  ->', n)
        else: open(os.path.join(d, 'table.xml'), 'wb').write(c); print('  -> table.xml')
    else: print('  ', re.sub(r'<[^>]+>|\s+', ' ', c.decode('utf8', 'replace'))[:500])
