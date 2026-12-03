import requests, pandas as pd, io
pd.set_option('display.width',250); pd.set_option('display.max_columns',80); pd.set_option('display.max_rows',200)
m=pd.read_csv('data/ps1_mean_10as.csv')
m=m[m.nDetections>5]; print(m[['objID','raMean','decMean','raMeanErr','decMeanErr','epochMean','nDetections']].to_string())
oid=int(m.objID.iloc[0])
x=requests.get('https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/detection.csv',params={'objID':oid},timeout=300)
d=pd.read_csv(io.StringIO(x.text)); d.to_csv('data/ps1_detections.csv',index=False)
print(len(d)); print(d.columns.tolist())
print(d[['obsTime','ra','dec','raErr','decErr','filterID','psfFlux','psfFluxErr','psfQfPerfect','infoFlag','infoFlag2','infoFlag3']].sort_values('obsTime').to_string())
