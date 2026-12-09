import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import dl
sql = ("select p.objid,p.run,p.camcol,p.field,p.ra,p.dec,p.psfMag_u,p.psfMag_g,p.psfMag_r,p.psfMag_i,p.psfMag_z,p.psfMagErr_r,p.flags,p.mode,p.type "
       "from dbo.fGetNearbyObjAllEq(201.3079,54.9930,8) n join PhotoObjAll p on p.objid=n.objid where p.type=6 and p.psfMag_r between 14 and 22")
t = dl.get('https://skyserver.sdss.org/dr17/SkyServerWS/SearchTools/SqlSearch', 'q/sdss_stars_8arcmin.csv', params={'cmd': sql, 'format': 'csv'}, text=True)
print(t[:400], len(t.splitlines()))
