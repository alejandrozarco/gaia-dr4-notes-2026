import numpy as np, pandas as pd, sys
sys.path.insert(0,'code')
from astropy.time import Time
from astropy.coordinates import get_body_barycentric
import astropy.units as u
ra0,dec0=201.307924,54.996947; plx=40.72; t0=2017.5; PMRA,PMDEC=114.554,-11.606
def pfac(tj, ra, dec):
    e=get_body_barycentric('earth', Time(tj,format='jyear',scale='tdb'))
    x,y,z=[getattr(e,c).to(u.au).value for c in 'xyz']; a,d=np.radians(ra),np.radians(dec)
    return x*np.sin(a)-y*np.cos(a), x*np.cos(a)*np.sin(d)+y*np.sin(a)*np.sin(d)-z*np.cos(d)
def offs(ra,dec): return (np.asarray(ra)-ra0)*np.cos(np.radians(dec0))*3.6e6, (np.asarray(dec)-dec0)*3.6e6
cols='multiframeID,extNum,filterID,ra,dec,aperMag3,aperMag3Err,ppErrBits,classStat,xErr,yErr,mjdObs'.split(',')
w=pd.read_csv('data/wsa/uhsdr3_det.csv',comment='#',header=None,names=cols)
tw=Time(w.mjdObs.values,format='mjd').jyear; fa,fd=pfac(tw,ra0,dec0); wx,wy=offs(w.ra,w.dec); wx-=plx*fa; wy-=plx*fd
print('UHS epochs',tw.round(2), 'residual vs Gaia track RA*',(wx-PMRA*(tw-t0)).round(0),'Dec',(wy-PMDEC*(tw-t0)).round(0))
A=np.vstack([np.ones_like(tw),tw-t0]).T
cx=np.linalg.lstsq(A,wx,rcond=None)[0]; cy=np.linalg.lstsq(A,wy,rcond=None)[0]
rsx=wx-A@cx; rsy=wy-A@cy; cov=np.linalg.inv(A.T@A)
sig=30.0  # adopt 30 mas per-epoch (systematic floor, halo)
print('UHS-only 3-epoch pm', cx[1].round(1), cy[1].round(1), '+-', (sig*np.sqrt(cov[1,1])).round(1), 'resid', rsx.round(0), rsy.round(0))
# combined PS1 + UHS (no Gaia), allow PS1-UHS offset (different halo bias)
p=pd.read_csv('data/ps1_det_offsets_plxcorr.csv')
tp=p.jyear.values
T=np.concatenate([tp,tw])-t0; X=np.concatenate([p.dra_mas_plxcorr,wx]); Y=np.concatenate([p.ddec_mas_plxcorr,wy])
isu=np.concatenate([np.zeros(len(tp)),np.ones(len(tw))])
wts=np.concatenate([np.full(len(tp),1/100.),np.full(len(tw),1/30.)])
res={}
for lab,Amat in [('PS1+UHS common zero point',np.vstack([np.ones_like(T),T]).T),('PS1+UHS separate zero points',np.vstack([1-isu,isu,T]).T)]:
    Aw=Amat*wts[:,None]
    bx=np.linalg.lstsq(Aw,X*wts,rcond=None)[0]; by=np.linalg.lstsq(Aw,Y*wts,rcond=None)[0]
    c=np.linalg.inv(Aw.T@Aw)
    chix=np.sum(((X-Amat@bx)*wts)**2)/(len(X)-Amat.shape[1]); chiy=np.sum(((Y-Amat@by)*wts)**2)/(len(Y)-Amat.shape[1])
    e=np.sqrt(c[-1,-1]); print(lab,'pm',bx[-1].round(1),'+-',(e*np.sqrt(max(chix,1))).round(1),by[-1].round(1),'+-',(e*np.sqrt(max(chiy,1))).round(1),'redchi2',round(chix,2),round(chiy,2))
    res[lab]=(bx[-1],e*np.sqrt(max(chix,1)),by[-1],e*np.sqrt(max(chiy,1)))
rows=[dict(method='UHS-only J2015.07/K2019.48/H2023.39 (adopt 30 mas/epoch)',pmra=cx[1],e_pmra=sig*np.sqrt(cov[1,1]),pmdec=cy[1],e_pmdec=sig*np.sqrt(cov[1,1]))]
for k,v in res.items(): rows.append(dict(method=k+' (no Gaia data used)',pmra=v[0],e_pmra=v[1],pmdec=v[2],e_pmdec=v[3]))
old=pd.read_csv('data/pm_independent.csv'); new=pd.concat([old,pd.DataFrame(rows)],ignore_index=True); new.to_csv('data/pm_independent.csv',index=False)
pd.set_option('display.width',250); pd.set_option('display.max_colwidth',90); print(new[['method','pmra','e_pmra','pmdec','e_pmdec']].round(1).to_string())
