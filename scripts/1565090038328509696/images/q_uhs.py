import sys, os, re; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import dl
def wsa(q, db, name):
    h = dl.get('http://wsa.roe.ac.uk:8080/wsa/WSASQL', None, params={'database': db, 'programmeID': '107', 'from': 'source', 'formaction': 'freeform',
        'sqlstmt': q, 'emailAddress': '', 'format': 'CSV', 'compress': 'NONE', 'rows': '500', 'iFmt': 'html'}, text=True, timeout=600)
    m = re.search(r'href="([^"]+\.csv)"', h or '')
    if not m: print(re.sub('<[^>]*>', '', h or 'FAIL')[:1500]); return
    u = m.group(1); u = 'http://wsa.roe.ac.uk:8080' + u if u.startswith('/') else u
    print(dl.get(u, f'q/{name}.csv', text=True))
# all multiframe/detector images covering the position (any filter) in UHS DR3
q = ("select m.multiframeID, d.extNum, m.filterID, m.mjdObs, m.frameType, m.obsType, d.seeing, d.photZPCat from Multiframe m join "
     "MultiframeDetector d on m.multiframeID=d.multiframeID join CurrentAstrometry c on c.multiframeID=d.multiframeID and c.extNum=d.extNum "
     "where m.frameType like '%stack%' and m.frameType not like '%conf%' and dbo.fGreatCircleDist(c.centralRA,c.centralDec,201.3079,54.9970) < 8 order by m.mjdObs")
for db in ['UHSDR3', 'UKIDSSDR11PLUS']:
    print('==', db); wsa(q, db, f'uhs_frames_{db}')
