import sys; sys.path.insert(0,'code'); from esa import q
import pandas as pd; pd.set_option('display.width',250); pd.set_option('display.max_columns',200); pd.set_option('display.max_rows',500)
d=q("SELECT column_name FROM TAP_SCHEMA.columns WHERE table_name='gaiadr4.gaia_source'")
print(len(d)); print(' '.join(d.column_name))
for t in ['gaiadr4.gaia_source_environment','gaiadr4.xp_summary','gaiadr4.ap_class']:
    d=q(f"SELECT column_name FROM TAP_SCHEMA.columns WHERE table_name='{t}'"); print(t, None if d is None else ' '.join(d.column_name))
d=q("SELECT table_name FROM TAP_SCHEMA.tables WHERE schema_name='gaiadr4'"); print(' '.join(d.table_name))
