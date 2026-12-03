import warnings; warnings.filterwarnings('ignore')
from astropy.io.votable import parse
import pandas as pd
v=parse('data/vizier_allcat_10as.vot')
rows=[]
for res in v.resources:
    for t in res.tables:
        tb=t.to_table()
        r=tb['_r'] if '_r' in tb.colnames else None
        rows.append((t.name, len(tb), float(min(r)) if r is not None and len(tb) else None))
df=pd.DataFrame(rows,columns=['table','nrows','min_r_arcsec']); print(df.to_string()); df.to_csv('data/vizier_allcat_10as_summary.csv',index=False)
for res in v.resources:
    for t in res.tables:
        if t.name in ('IV/39/tic82','II/381/hlsp_ps1_tm'):
            print(t.name); print(t.to_table().to_pandas().T.to_string()[:3000])
