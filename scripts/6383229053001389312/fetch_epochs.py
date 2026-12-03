"""fetch_epochs.py - DR4 DataLink epoch astrometry and RVS single-star epoch parameters for the given source ids. Same request shape as dr4_fetch.datalink. ESA only."""
import io, os, sys, time, zipfile
import requests  # the original run used a logged-in archive session; these public tables are also served without a login
V = sys.argv[1]; ids = sys.argv[2:]
s = requests.Session()
utc = lambda: time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())
for rt in ['EPOCH_ASTROMETRY', 'EPOCH_PARAMETERS_RVS_SINGLE']:
    for sid in ids:
        d = os.path.join(V, 'data', sid, rt.lower()); os.makedirs(d, exist_ok=True)
        r = None
        for k in range(4):
            try:
                r = s.post('https://gea.esac.esa.int/data-server/data', data={'RETRIEVAL_TYPE': rt, 'ID': sid, 'RELEASE': 'Gaia DR4',
                           'DATA_STRUCTURE': 'DATAMODEL_GAIA', 'FORMAT': 'votable', 'VALID_DATA': 'false'}, timeout=(20, 900))
                if r.status_code in (200, 400, 401, 403, 404): break
                print(f'{utc()} {sid} {rt}: try {k+1} HTTP {r.status_code}')
            except Exception as e:
                print(f'{utc()} {sid} {rt}: try {k+1} {type(e).__name__}')
            time.sleep([30, 90, 240, 0][k])
        if r is None: print(f'{utc()} HOLE {sid} {rt}: no response after 4 tries'); continue
        c = r.content
        if r.status_code != 200 or len(c) < 200:
            print(f'{utc()} HOLE {sid} {rt}: HTTP {r.status_code}, {len(c)} bytes: {c[:200]!r}'); continue
        if c[:2] == b'PK':
            z = zipfile.ZipFile(io.BytesIO(c)); names = []
            for n in z.namelist(): open(os.path.join(d, os.path.basename(n)), 'wb').write(z.read(n)); names.append(os.path.basename(n))
        else: open(os.path.join(d, 'table.xml'), 'wb').write(c); names = ['table.xml']
        print(f'{utc()} {sid} {rt}: {len(c)} bytes -> {names}')
