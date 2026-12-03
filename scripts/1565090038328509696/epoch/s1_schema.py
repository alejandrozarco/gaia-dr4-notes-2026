import sys; sys.path.insert(0, sys.argv[1])
from esa import q
d=sys.argv[2]
t=q("SELECT schema_name, table_name, description FROM TAP_SCHEMA.tables WHERE schema_name LIKE 'gaiadr4%'", d+'/tap_tables_dr4.csv')
print(t.to_string() if t is not None else None)
