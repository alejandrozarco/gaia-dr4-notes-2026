import sys; sys.path.insert(0,'code'); from esa import q
import pandas as pd; pd.set_option('display.width',250); pd.set_option('display.max_columns',300); pd.set_option('display.max_rows',500)
T=1565090038328509696; A=1565090003967879424
ra,dec=201.30792,54.99695; ara,adec=201.307387,54.987832
def show(name, df):
    print('=====',name, None if df is None else len(df))
    if df is not None and len(df): print(df.T.to_string() if len(df)<=3 else df.to_string())
d=q(f"SELECT * FROM gaiadr4.gaia_source WHERE source_id IN ({T},{A})",'data/dr4_target_alcor.csv'); show('dr4 gs',d)
d=q(f"SELECT * FROM gaiadr3.gaia_source WHERE source_id IN ({T},{A})",'data/dr3_target_alcor.csv'); show('dr3 gs',d)
d=q(f"SELECT *, DISTANCE(POINT({ara},{adec}),POINT(ra,dec))*3600 AS sep_alcor FROM gaiadr4.all_source_astrometry WHERE 1=CONTAINS(POINT(ra,dec),CIRCLE({ara},{adec},0.012))",'data/dr4_allsrc_astrom_alcor45as.csv'); show('all_source_astrometry 45as Alcor',d[['source_id','sep_alcor','ra','dec','raw_g_mean_mag','parallax','parallax_error','pmra','pmdec','ruwe','in_gaia_source','astro_pipeline','duplicated_source','spurious_class','quality_flag','sea_env_flag','num_components','ipd_frac_multi_peak']] if d is not None else d)
d=q(f"SELECT * FROM gaiadr4.all_source_astrometry WHERE source_id={T}"); show('all_source_astrometry T',d)
d=q(f"SELECT * FROM gaiadr4.all_source_flags WHERE source_id IN ({T},{A})"); show('flags',d)
d=q(f"SELECT *, DISTANCE(POINT({ara},{adec}),POINT(ra,dec))*3600 AS sep_alcor FROM gaiadr4.gaia_source_environment WHERE 1=CONTAINS(POINT(ra,dec),CIRCLE({ara},{adec},0.012))",'data/dr4_env_alcor45as.csv'); show('env',d)
d=q(f"SELECT * FROM gaiadr4.gaia_source_environment WHERE parent_source_id IN ({T},{A}) OR source_id IN ({T},{A})"); show('env parent',d)
d=q(f"SELECT * FROM gaiadr4.dr3_neighbourhood WHERE source_id IN ({T},{A})"); show('dr3nb',d)
d=q(f"SELECT * FROM gaiadr4.xp_summary WHERE source_id={T}"); show('xp',d)
d=q(f"SELECT * FROM gaiadr4.ap_class WHERE source_id={T}"); show('apclass',d)
d=q(f"SELECT source_id,teff_espucd,teff_espucd_uncertainty,flags_espucd,youthindex_espucd,spectraltype_espels,teff_gspphot,logg_gspphot,distance_gspphot,absmag_g_gspphot,absmag_j_gspphot,absmag_ks_gspphot,absmag_w1_gspphot FROM gaiadr4.ap_xp WHERE source_id={T}"); show('apxp',d)
d=q(f"SELECT * FROM gaiadr4.spurious_signal WHERE source_id={T}"); show('spur',d)
d=q(f"SELECT * FROM gaiadr4.optical_pair WHERE source_id IN ({T},{A}) OR source_id_secondary IN ({T},{A})"); show('optpair',d)
d=q(f"SELECT * FROM gaiadr4.nss_resolved_pair WHERE source_id IN ({T},{A}) OR source_id_secondary IN ({T},{A})",'data/dr4_nss_resolved_pair.csv'); show('nssrp',d)
d=q(f"SELECT *, DISTANCE(POINT({ara},{adec}),POINT(ra,dec))*3600 AS sep_alcor FROM gaiadr4.bright_source_astrometry WHERE 1=CONTAINS(POINT(ra,dec),CIRCLE({ara},{adec},0.012))",'data/dr4_bright_alcor.csv'); show('bright alcor',d)
