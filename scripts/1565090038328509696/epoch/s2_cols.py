import sys; sys.path.insert(0, sys.argv[1])
from esa import q
d=sys.argv[2]
c=q("SELECT table_name, column_name, description FROM TAP_SCHEMA.columns WHERE table_name LIKE 'gaiadr4.%' AND (column_name LIKE '%epoch%' OR column_name LIKE '%has_%' OR column_name LIKE '%datalink%' OR column_name LIKE '%transit%' OR column_name LIKE '%scan%')", d+'/tap_cols_epoch.csv')
for _,r in c.iterrows(): print(r.table_name, r.column_name, '|', str(r.description)[:160].replace('\n',' '))
