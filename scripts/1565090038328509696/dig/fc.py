import warnings; warnings.filterwarnings('ignore')
from astroquery.vizier import Vizier
v=Vizier(); v.VIZIER_SERVER='vizier.cfa.harvard.edu'; v.TIMEOUT=300
import sys
for kw in sys.argv[1:]:
    try:
        r=v.find_catalogs(kw)
        print('##',kw)
        for k,c in list(r.items())[:25]: print(k, '|', c.description[:110])
    except Exception as e: print(kw,'ERR',e)
