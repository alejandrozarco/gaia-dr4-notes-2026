import sys; sys.path.insert(0,'code'); from esa import q
import pandas as pd; pd.set_option('display.width',250); pd.set_option('display.max_columns',200); pd.set_option('display.max_rows',500)
T=1565090038328509696
ra,dec=201.30792,54.99695
# 5' cone around target
d=q(f"""SELECT * , DISTANCE(POINT({ra},{dec}),POINT(ra,dec))*3600 AS sep FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT(ra,dec),CIRCLE({ra},{dec},0.0833))""", 'data/dr4_cone5arcmin.csv')
print(len(d))
print(d.sort_values('sep')[['source_id','sep','ra','dec','phot_g_mean_mag','bp_rp','parallax','parallax_error','pmra','pmdec','ruwe','astrometric_params']].head(40).to_string())
d3=q(f"""SELECT * , DISTANCE(POINT({ra},{dec}),POINT(ra,dec))*3600 AS sep FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT(ra,dec),CIRCLE({ra},{dec},0.0833))""", 'data/dr3_cone5arcmin.csv')
print(len(d3))
print(d3.sort_values('sep')[['source_id','sep','ra','dec','phot_g_mean_mag','bp_rp','parallax','parallax_error','pmra','pmdec','ruwe','astrometric_params_solved']].head(20).to_string())
