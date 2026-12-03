import requests, pandas as pd, io
pd.set_option('display.width',250); pd.set_option('display.max_columns',50); pd.set_option('display.max_colwidth',40)
url='https://simbad.harvard.edu/simbad/sim-tap/sync'
def tap(adql,out=None):
    r=requests.post(url,data={'REQUEST':'doQuery','LANG':'ADQL','FORMAT':'csv','QUERY':adql},timeout=300)
    r.raise_for_status(); df=pd.read_csv(io.StringIO(r.text))
    if out: df.to_csv(out,index=False)
    return df
d=tap("""SELECT b.main_id, b.ra, b.dec, b.otype, b.sp_type, b.plx_value, b.pmra, b.pmdec, b.rvz_radvel,
 DISTANCE(POINT('ICRS',201.30792,54.99695),POINT('ICRS',b.ra,b.dec))*3600 AS sep
 FROM basic b WHERE CONTAINS(POINT('ICRS',b.ra,b.dec),CIRCLE('ICRS',201.30792,54.99695,0.016667))=1 ORDER BY sep""",'data/simbad_60as_target.csv')
print(d.to_string())
d=tap("""SELECT b.main_id, b.ra, b.dec, b.otype, b.sp_type, b.plx_value, b.pmra, b.pmdec, b.rvz_radvel,
 DISTANCE(POINT('ICRS',201.30792,54.99695),POINT('ICRS',b.ra,b.dec))*3600 AS sep
 FROM basic b WHERE CONTAINS(POINT('ICRS',b.ra,b.dec),CIRCLE('ICRS',201.30792,54.99695,0.0833))=1 ORDER BY sep""",'data/simbad_5arcmin_target.csv')
print(d.to_string())
for name in ['Alcor','Mizar','Alcor B','Mizar B','* 80 UMa B','* zet UMa B']:
    d=tap(f"""SELECT b.main_id,b.ra,b.dec,b.otype,b.sp_type,b.plx_value,b.pmra,b.pmdec,b.rvz_radvel, b.oid FROM basic b JOIN ident i ON i.oidref=b.oid WHERE i.id='{name}'""")
    print(name); print(d.to_string())
