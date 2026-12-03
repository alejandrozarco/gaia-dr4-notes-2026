import sys; sys.path.insert(0,'code'); from esa import q
import pandas as pd; pd.set_option('display.width',250); pd.set_option('display.max_columns',300); pd.set_option('display.max_rows',500)
mra,mdec=200.98142,54.92535
cols="source_id,ra,dec,phot_g_mean_mag,bp_rp,parallax,parallax_error,pmra,pmra_error,pmdec,pmdec_error,ruwe,astrometric_params,radial_velocity,radial_velocity_error,ipd_frac_multi_peak,astrometric_excess_noise,astrometric_gof_al"
d=q(f"SELECT {cols}, DISTANCE(POINT({mra},{mdec}),POINT(ra,dec))*3600 AS sep FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT(ra,dec),CIRCLE({mra},{mdec},0.0056))",'data/dr4_mizar20as.csv'); print(d.to_string())
d=q(f"SELECT *, DISTANCE(POINT({mra},{mdec}),POINT(ra,dec))*3600 AS sep FROM gaiadr4.bright_source_astrometry WHERE 1=CONTAINS(POINT(ra,dec),CIRCLE({mra},{mdec},0.0056))",'data/dr4_bright_mizar.csv'); print('bright', None if d is None else d[['source_id','ra','dec','parallax','parallax_error','pmra','pmdec','ruwe','matched_source_id']].to_string())
d=q(f"SELECT {cols.replace('astrometric_params','astrometric_params_solved')}, DISTANCE(POINT({mra},{mdec}),POINT(ra,dec))*3600 AS sep FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT(ra,dec),CIRCLE({mra},{mdec},0.0056))",'data/dr3_mizar20as.csv'); print(d.to_string())
ids=','.join(str(x) for x in pd.read_csv('data/dr4_mizar20as.csv').source_id)
if ids:
    d=q(f"SELECT * FROM gaiadr4.nss_resolved_pair WHERE source_id IN ({ids}) OR source_id_secondary IN ({ids})",'data/dr4_nss_rp_mizar.csv'); print('nssrp', None if d is None else d.T.to_string()[:4000])
# Alcor environment: any DR4 entries within 3" of Alcor in all_source_astrometry/crowded/environment
ara,adec=201.307387,54.987832
for t in ['all_source_astrometry','gaia_source_environment','crowded_field_source']:
    d=q(f"SELECT source_id,ra,dec, DISTANCE(POINT({ara},{adec}),POINT(ra,dec))*3600 AS sep FROM gaiadr4.{t} WHERE 1=CONTAINS(POINT(ra,dec),CIRCLE({ara},{adec},0.0014))"); print(t,'within 5as of Alcor:', None if d is None else d.to_string())
