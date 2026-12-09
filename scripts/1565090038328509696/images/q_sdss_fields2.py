import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import dl
sql = ("select f.run,f.rerun,f.camcol,f.field,f.mjd_r,f.quality,f.ramin,f.ramax,f.decmin,f.decmax from Field f "
       "where 201.3079 between f.ramin and f.ramax and 54.9970 between f.decmin and f.decmax order by f.run")
print(dl.get('https://skyserver.sdss.org/dr17/SkyServerWS/SearchTools/SqlSearch', 'q/sdss_fields_bounds.csv', params={'cmd': sql, 'format': 'csv'}, text=True))
