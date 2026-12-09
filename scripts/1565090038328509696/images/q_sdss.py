import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import dl
sql = ("select distinct p.run,p.rerun,p.camcol,p.field,f.mjd_r,f.quality,f.ramin,f.ramax,f.decmin,f.decmax from dbo.fGetNearbyObjAllEq(201.3079,54.9970,1.5) n "
       "join PhotoObjAll p on p.objid=n.objid join Field f on f.fieldid=p.fieldid order by p.run")
t = dl.get('https://skyserver.sdss.org/dr17/SkyServerWS/SearchTools/SqlSearch', 'q/sdss_fields.csv', params={'cmd': sql, 'format': 'csv'}, text=True)
print(t)
