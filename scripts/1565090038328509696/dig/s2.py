import requests, pandas as pd, io
pd.set_option('display.width',250); pd.set_option('display.max_colwidth',60)
url='https://simbad.harvard.edu/simbad/sim-tap/sync'
def tap(adql):
    r=requests.post(url,data={'REQUEST':'doQuery','LANG':'ADQL','FORMAT':'csv','QUERY':adql},timeout=300); r.raise_for_status(); return pd.read_csv(io.StringIO(r.text))
d=tap("""SELECT i.id, b.main_id, b.ra, b.dec, b.otype, b.sp_type FROM ident i JOIN basic b ON i.oidref=b.oid WHERE i.id LIKE '%g UMa%' OR i.id LIKE '%80 UMa%' OR i.id LIKE 'Alcor%'""")
print(d.to_string())
d=tap("""SELECT h.link_bibcode, b.main_id, b.otype, b.ra, b.dec FROM h_link h JOIN basic b ON b.oid=h.child WHERE h.parent=529551""")
print('children of Alcor:'); print(d.to_string())
d=tap("""SELECT b.main_id,b.otype,b.ra,b.dec FROM h_link h JOIN basic b ON b.oid=h.parent WHERE h.child=529551""")
print('parents of Alcor:'); print(d.to_string())
d=tap("""SELECT count(*) AS n FROM ref r JOIN has_ref h ON h.oidbibref=r.oidbib WHERE h.oidref=529551""")
print('n refs Alcor', d.to_string())
