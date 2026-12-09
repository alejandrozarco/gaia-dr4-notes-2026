import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import dl
cols = '[objID,raMean,decMean,nDetections,gMeanPSFMag,rMeanPSFMag,iMeanPSFMag,zMeanPSFMag,yMeanPSFMag,iMeanKronMag]'
t = dl.get('https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.csv', 'q/ps1_dr2_mean_8arcmin.csv',
           params={'ra': 201.3077, 'dec': 54.9930, 'radius': 0.135, 'nDetections.gte': 5, 'columns': cols, 'pagesize': 5000}, text=True)
print(t[:300], len(t.splitlines()))
