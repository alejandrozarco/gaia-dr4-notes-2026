import requests, re, io, sys, pandas as pd
pd.set_option('display.width',250); pd.set_option('display.max_columns',60)
def wsa(db,q):
    r=requests.get('http://wsa.roe.ac.uk:8080/wsa/WSASQL',params={'database':db,'programmeID':'107','from':'source','formaction':'freeform','sqlstmt':q,'emailAddress':'','format':'CSV','compress':'NONE','rows':'200','iFmt':'html'},timeout=300)
    h=r.text
    m=re.search(r'href="([^"]+\.csv)"',h)
    if m:
        u=m.group(1); 
        if u.startswith('/'): u='http://wsa.roe.ac.uk:8080'+u
        c=requests.get(u,timeout=300).text
        return pd.read_csv(io.StringIO(c))
    # parse html table
    try:
        return pd.read_html(io.StringIO(h))[-1]
    except Exception as e:
        print(re.sub('<[^>]*>','',h)[:2000]); return None
q="""SELECT s.sourceID,s.ra,s.dec,s.jAperMag3,s.jAperMag3Err,s.kAperMag3,s.kAperMag3Err,s.jppErrBits,s.kppErrBits,s.jClass,s.kClass,s.mergedClass,s.priOrSec,
 m1.mjdObs as jmjd, m2.mjdObs as kmjd
 FROM uhsSource s JOIN uhsMergeLog l ON s.frameSetID=l.frameSetID
 LEFT JOIN Multiframe m1 ON l.jmfID=m1.multiframeID LEFT JOIN Multiframe m2 ON l.kmfID=m2.multiframeID
 WHERE s.ra between 201.300 and 201.316 and s.dec between 54.9925 and 55.0015"""
d=wsa('UHSDR3',q)
if d is not None:
    d.to_csv('data/wsa/uhsdr3_box.csv',index=False)
    import numpy as np
    d['sep']=np.hypot((d.ra-201.30792)*np.cos(np.radians(55))*3600,(d.dec-54.99695)*3600)
    print(d.sort_values('sep').to_string())
