import sys; sys.path.insert(0, sys.argv[1])
from esa import q
import pandas as pd
pd.set_option('display.width',250)
d=sys.argv[2]
a=q("""SELECT source_id, ra, dec, phot_g_mean_mag, parallax, parallax_error, pmra, pmdec, ruwe,
 DISTANCE(POINT(ra,dec),POINT(201.30738749,54.98783223))*3600 AS sep_alcor
 FROM gaiadr4.gaia_source
 WHERE 1=CONTAINS(POINT(ra,dec),CIRCLE(201.30738749,54.98783223,0.08))
 AND (phot_g_mean_mag BETWEEN 18 AND 20.2 OR source_id IN (1565090038328509696,1565090003967879424))""", d+'/field_cone.csv')
print(len(a))
ids=','.join(str(x) for x in a.source_id)
f=q(f"SELECT source_id, has_epoch_astrometry, has_epoch_image, has_epoch_photometry FROM gaiadr4.all_source_flags WHERE source_id IN ({ids})")
m=a.merge(f,on='source_id',how='left'); m.to_csv(d+'/flags_field.csv',index=False)
print(m.sort_values('sep_alcor').to_string())
print(m.has_epoch_astrometry.value_counts(dropna=False))
