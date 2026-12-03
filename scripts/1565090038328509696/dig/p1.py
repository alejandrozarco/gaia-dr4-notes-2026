import requests, pandas as pd, io, json
pd.set_option('display.width',250); pd.set_option('display.max_columns',80)
ra,dec=201.30792,54.99695
base='https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2'
for tab,r in [('mean',10/3600),('stack',10/3600),('forced_mean',10/3600)]:
    try:
        x=requests.get(f'{base}/{tab}.csv',params={'ra':ra,'dec':dec,'radius':r,'nDetections.gte':1},timeout=180)
        print(tab,x.status_code); df=pd.read_csv(io.StringIO(x.text)); df.to_csv(f'data/ps1_{tab}_10as.csv',index=False)
        cols=[c for c in df.columns if c in ('objID','raMean','decMean','raStack','decStack','nDetections','epochMean','objInfoFlag','qualityFlag') or c.endswith('MeanPSFMag') or c.endswith('MeanPSFMagErr') or c.endswith('PSFMag') and 'Stack' not in c or c.endswith('PSFMagErr') or c.endswith('MeanKronMag')]
        print(df[cols].T.to_string())
    except Exception as e: print(tab,'ERR',e)
