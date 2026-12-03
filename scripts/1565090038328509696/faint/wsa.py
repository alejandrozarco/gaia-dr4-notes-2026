import requests, re, io, pandas as pd
def wsa(q, db='UHSDR3'):
    r = requests.get('http://wsa.roe.ac.uk:8080/wsa/WSASQL', params={'database': db, 'programmeID': '107', 'from': 'source', 'formaction': 'freeform',
        'sqlstmt': q, 'emailAddress': '', 'format': 'CSV', 'compress': 'NONE', 'rows': '500', 'iFmt': 'html'}, timeout=600)
    m = re.search(r'href="([^"]+\.csv)"', r.text)
    if m:
        u = m.group(1); u = 'http://wsa.roe.ac.uk:8080' + u if u.startswith('/') else u
        t = requests.get(u, timeout=600).text.splitlines()
        hdr = t[0].lstrip('# ').strip().split(',')
        body = [l for l in t if l.strip() and not l.startswith('#')]
        return pd.read_csv(io.StringIO('\n'.join(body)), names=hdr, skipinitialspace=True)
    print(re.sub('<[^>]*>', '', r.text)[:3000]); return None
