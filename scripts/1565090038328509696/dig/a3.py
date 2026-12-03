import sys; sys.path.insert(0,'code'); from esa import q
import pandas as pd; pd.set_option('display.width',250); pd.set_option('display.max_columns',200); pd.set_option('display.max_rows',500)
for t in ['all_source_astrometry','all_source_flags','all_source_match','bright_source_astrometry','dr3_neighbourhood','ap_xp','crowded_field_source','spurious_signal','optical_pair','nss_resolved_pair']:
    d=q(f"SELECT column_name FROM TAP_SCHEMA.columns WHERE table_name='gaiadr4.{t}'"); print(t,':', None if d is None else ' '.join(d.column_name)); print()
