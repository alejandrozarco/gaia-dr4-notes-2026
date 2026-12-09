import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import dl
t = dl.get('https://irsa.ipac.caltech.edu/ibe/search/twomass/allsky/allsky', 'q/2mass_ibe_search.tbl',
           params={'POS': '201.30740,54.99696'}, text=True)
print(t[:4000] if t else 'FAIL')
