import warnings; warnings.filterwarnings('ignore')
from astroquery.vizier import Vizier
from astroquery.simbad import Simbad
import astropy.units as u
from astropy.coordinates import SkyCoord
import pandas as pd
pd.set_option('display.width',250); pd.set_option('display.max_columns',100)
c=SkyCoord(201.30792,54.99695,unit='deg')
Vizier.ROW_LIMIT=-1
Vizier.VIZIER_SERVER='vizier.cfa.harvard.edu'
v=Vizier(columns=['*','_r'],row_limit=-1); v.VIZIER_SERVER='vizier.cfa.harvard.edu'; v.TIMEOUT=900
res=v.query_region(c,radius=10*u.arcsec)
rows=[]
for t in res:
    m=t.meta.get('name','?'); desc=t.meta.get('description','')
    rows.append((t.meta.get('name'), len(t), desc[:90], float(min(t['_r'])) if '_r' in t.colnames else None))
df=pd.DataFrame(rows,columns=['cat','n','desc','rmin'])
df.to_csv('data/vizier_10as_catalogs.csv',index=False)
print(df.to_string())
import pickle
pickle.dump({t.meta.get('name'):t.to_pandas() for t in res}, open('data/vizier_10as_tables.pkl','wb'))
