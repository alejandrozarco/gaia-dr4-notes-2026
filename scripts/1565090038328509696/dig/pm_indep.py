import numpy as np, pandas as pd
from astropy.time import Time
from astropy.coordinates import get_body_barycentric
import astropy.units as u
ra0,dec0=201.307924,54.996947; plx=40.72; t0=2017.5
PMRA,PMDEC=114.554,-11.606
def pfac(tj, ra, dec):
    e=get_body_barycentric('earth', Time(tj,format='jyear',scale='tdb'))
    x,y,z=[getattr(e,c).to(u.au).value for c in 'xyz']
    a,d=np.radians(ra),np.radians(dec)
    return x*np.sin(a)-y*np.cos(a), x*np.cos(a)*np.sin(d)+y*np.sin(a)*np.sin(d)-z*np.cos(d)
def offs(ra,dec): return (np.asarray(ra)-ra0)*np.cos(np.radians(dec0))*3.6e6, (np.asarray(dec)-dec0)*3.6e6
out=[]
# PS1 detections
d=pd.read_csv('data/ps1_detections.csv'); d=d[d.psfQfPerfect>0.9]
t=Time(d.obsTime.values,format='mjd').jyear; dt=t-t0
fa,fd=pfac(t,ra0,dec0); dx,dy=offs(d.ra,d.dec)
dxc,dyc=dx-plx*fa, dy-plx*fd                 # parallax removed
A=np.vstack([np.ones_like(dt),dt]).T; cov=np.linalg.inv(A.T@A)
cx=np.linalg.lstsq(A,dxc,rcond=None)[0]; cy=np.linalg.lstsq(A,dyc,rcond=None)[0]
sx=np.std(dxc-A@cx,ddof=2); sy=np.std(dyc-A@cy,ddof=2)
out.append(dict(method='PS1 DR2 detections only, 18 epochs 2010.1-2014.4, plx fixed 40.72',pmra=cx[1],e_pmra=sx*np.sqrt(cov[1,1]),pmdec=cy[1],e_pmdec=sy*np.sqrt(cov[1,1]),note=f'per-epoch scatter RA {sx:.0f} mas, Dec {sy:.0f} mas'))
# Two-point PS1 mean -> Gaia DR4 position
tm=dt.mean(); mx,my=dxc.mean(),dyc.mean()
ex=np.hypot(np.std(dxc)/np.sqrt(len(dxc)),10); ey=np.hypot(np.std(dyc)/np.sqrt(len(dyc)),10)
out.append(dict(method=f'PS1 mean epoch {t0+tm:.2f} (plx-corrected) -> Gaia DR4 2017.5 position',pmra=-mx/(-tm) if False else (0-mx)/(0-tm),e_pmra=ex/abs(tm),pmdec=(0-my)/(0-tm),e_pmdec=ey/abs(tm),note='uses only Gaia position, not Gaia pm'))
# residuals of PS1 vs Gaia DR4 track
rx=dxc-PMRA*dt; ry=dyc-PMDEC*dt
out.append(dict(method='PS1 residuals from Gaia DR4 5-par track (mean)',pmra=np.nan,e_pmra=np.nan,pmdec=np.nan,e_pmdec=np.nan,note=f'mean dRA* {rx.mean():.0f}+-{rx.std()/np.sqrt(len(rx)):.0f} mas, mean dDec {ry.mean():.0f}+-{ry.std()/np.sqrt(len(ry)):.0f} mas (Alcor lies ~S; halo bias expected toward -Dec)'))
# SDSS
s=pd.read_csv('data/sdss_dr17_6as.csv',comment='#').iloc[0]
ts=Time(s.mjd,format='mjd').jyear; fa_s,fd_s=pfac(ts,ra0,dec0); sx_,sy_=offs(s.ra,s.dec); sx_-=plx*fa_s; sy_-=plx*fd_s
out.append(dict(method=f'SDSS DR17 {ts:.2f} (mode 4, raErr 1.6as) -> Gaia DR4 position',pmra=(0-sx_)/(t0-ts)*-1*-1 if False else (0-sx_)/(t0-ts),e_pmra=1590/(t0-ts),pmdec=(0-sy_)/(t0-ts),e_pmdec=1590/(t0-ts),note='junk-quality detection in Alcor halo'))
# Gaia DR3 2-param mean position (epoch 2016.0, no parallax term) -> DR4
g3=pd.read_csv('data/dr3_target_alcor.csv'); g3=g3[g3.source_id==1565090038328509696].iloc[0]
gx,gy=offs(g3.ra,g3.dec)
out.append(dict(method='Gaia DR3 2-param position 2016.0 -> DR4 2017.5 (Gaia-internal)',pmra=(0-gx)/1.5,e_pmra=np.hypot(g3.ra_error,0.14)/1.5,pmdec=(0-gy)/1.5,e_pmdec=np.hypot(g3.dec_error,0.15)/1.5,note='DR3 2-par pos absorbs parallax as noise; not independent of Gaia'))
# Gaia DR2 2-param 2015.5
out.append(dict(method='Gaia DR2 2-param position 2015.5 -> DR4 2017.5 (Gaia-internal)',pmra=(0-offs(201.30782234445,54.99696255233)[0])/2.0,e_pmra=6.3/2,pmdec=(0-offs(201.30782234445,54.99696255233)[1])/2.0,e_pmdec=9.7/2,note='DR2 errors 6-10 mas'))
o=pd.DataFrame(out); o.to_csv('data/pm_independent.csv',index=False)
pd.set_option('display.width',250); pd.set_option('display.max_colwidth',120); print(o.to_string())
pd.DataFrame(dict(jyear=t,dra_mas_plxcorr=dxc,ddec_mas_plxcorr=dyc,res_ra_vs_gaia=rx,res_dec_vs_gaia=ry,filterID=d.filterID.values)).to_csv('data/ps1_det_offsets_plxcorr.csv',index=False)
