import numpy as np, pandas as pd
import astropy.units as u
from astropy.coordinates import SkyCoord, Galactic, ICRS, Galactocentric
K=4.74047
T=dict(name='target DR4',ra=201.307924,dec=54.996947,plx=40.664+0.051,eplx=0.168,pmra=114.554,epmra=0.097,pmdec=-11.606,epmdec=0.096)
objs=[
 dict(name='Alcor DR4 (instantaneous, photocentre)',ra=201.307387,dec=54.987832,plx=40.587+0.053,eplx=0.058,pmra=112.614,epmra=0.031,pmdec=-31.190,epmdec=0.033,rv=-6.23),
 dict(name='Alcor HGCA long-term Hip-Gaia (EDR3)',ra=201.307387,dec=54.987832,plx=40.587+0.053,eplx=0.058,pmra=117.441,epmra=0.012,pmdec=-22.199,epmdec=0.014,rv=-8.9),
 dict(name='Alcor Hipparcos 2007',ra=201.307387,dec=54.987832,plx=39.91,eplx=0.13,pmra=120.21,epmra=0.12,pmdec=-16.04,epmdec=0.14,rv=-8.9),
 dict(name='Mizar A DR4',ra=200.982462,dec=54.925249,plx=40.056,eplx=0.179,pmra=121.935,epmra=0.089,pmdec=-22.957,epmdec=0.095,rv=-6.31),
 dict(name='Mizar B DR4',ra=200.985644,dec=54.921679,plx=40.829,eplx=0.119,pmra=114.625,epmra=0.069,pmdec=-26.899,epmdec=0.067,rv=-7.80),
 dict(name='Mizar A HGCA long-term',ra=200.982462,dec=54.925249,plx=40.21,eplx=0.46,pmra=121.875,epmra=0.044,pmdec=-22.704,epmdec=0.047,rv=-6.31),
]
# Mizar AB mass-weighted barycentre pm (A ~4.9 Msun [Aa+Ab], B ~3.2 Msun [Ba+Bb]; approx literature-level values)
mA,mB=4.9,3.2
objs.append(dict(name='Mizar AB barycentre (mass-wtd DR4; mA=4.9,mB=3.2 approx)',ra=200.9834,dec=54.9240,plx=(40.056+40.829)/2,eplx=0.3,
  pmra=(mA*121.935+mB*114.625)/(mA+mB),epmra=1.0,pmdec=(mA*-22.957+mB*-26.899)/(mA+mB),epmdec=1.0,rv=-7.0))
tc=SkyCoord(T['ra']*u.deg,T['dec']*u.deg)
rows=[]
G=6.674e-11; Msun=1.989e30; AU=1.496e11
for o in objs:
    c=SkyCoord(o['ra']*u.deg,o['dec']*u.deg); sep=tc.separation(c).arcsec
    dpa,dpd=T['pmra']-o['pmra'],T['pmdec']-o['pmdec']; dpm=np.hypot(dpa,dpd)
    edpm=np.hypot(np.hypot(T['epmra'],o['epmra'])*dpa/dpm,np.hypot(T['epmdec'],o['epmdec'])*dpd/dpm)
    plx_ref=o['plx']; dv=K*dpm/plx_ref
    sep_au=sep*1000/plx_ref
    rows.append(dict(ref=o['name'],sep_arcsec=sep,sep_au=sep_au,dpmra=dpa,dpmdec=dpd,dpm=dpm,e_dpm=edpm,dvtan_kms=dv,dplx=T['plx']-o['plx'],e_dplx=np.hypot(T['eplx'],o['eplx'])))
df=pd.DataFrame(rows)
def vesc(M,r_au): return np.sqrt(2*G*M*Msun/(r_au*AU))/1e3
def vcirc(M,r_au): return np.sqrt(G*M*Msun/(r_au*AU))/1e3
df['vesc_Alcor2.2Msun_kms']=vesc(2.2,df.sep_au); df['vesc_Alcor+Mizar_10.3Msun_kms']=vesc(10.3,df.sep_au)
pd.set_option('display.width',250); pd.set_option('display.max_columns',30)
print(df.round(3).to_string())
df.to_csv('data/kinematics_relative.csv',index=False)
r_alc=df.sep_au.iloc[0]
print(f'\nAlcor-target projected sep {df.sep_arcsec.iloc[0]:.2f}" = {r_alc:.0f} au; v_esc(2.05/2.2/2.4 Msun) = {vesc(2.05,r_alc):.2f}/{vesc(2.2,r_alc):.2f}/{vesc(2.4,r_alc):.2f} km/s; v_circ(2.2)={vcirc(2.2,r_alc):.2f}')
# Hill radius of Alcor in Mizar field
dAM=SkyCoord(201.307387*u.deg,54.987832*u.deg).separation(SkyCoord(200.9834*u.deg,54.9240*u.deg)).arcsec*1000/40.6
print(f'Alcor-Mizar projected sep {dAM:.0f} au; Alcor Hill radius ~ {dAM*(2.2/(3*8.1))**(1/3):.0f} au')
# Parallax distance consistency
print('target plx (bias-corr) %.3f +- %.3f ; Alcor %.3f +- %.3f ; diff %.3f +- %.3f mas => dd = %.3f +- %.3f pc'%(T['plx'],T['eplx'],objs[0]['plx'],objs[0]['eplx'],T['plx']-objs[0]['plx'],np.hypot(T['eplx'],objs[0]['eplx']),1000/objs[0]['plx']-1000/T['plx'],1000/T['plx']**2*np.hypot(T['eplx'],objs[0]['eplx'])))
# UVW
def uvw(ra,dec,plx,pmra,pmdec,rv):
    c=SkyCoord(ra=ra*u.deg,dec=dec*u.deg,distance=(1000/plx)*u.pc,pm_ra_cosdec=pmra*u.mas/u.yr,pm_dec=pmdec*u.mas/u.yr,radial_velocity=rv*u.km/u.s,frame='icrs')
    g=c.galactic; v=g.velocity
    return v.d_x.to(u.km/u.s).value, v.d_y.to(u.km/u.s).value, v.d_z.to(u.km/u.s).value
print('\nHeliocentric UVW (U to GC), km/s')
uv=[]
for o in [objs[1],objs[0],objs[5],objs[4]]:
    U,V,W=uvw(o['ra'],o['dec'],o['plx'],o['pmra'],o['pmdec'],o['rv']); uv.append((o['name'],o['rv'],U,V,W)); print(f"{o['name']:45s} rv={o['rv']:6.2f}  U={U:6.2f} V={V:6.2f} W={W:6.2f}")
ref=np.array(uv[0][2:])
best=None
for rv in np.arange(-20,5.01,0.05):
    U,V,W=uvw(T['ra'],T['dec'],T['plx'],T['pmra'],T['pmdec'],rv); dd=np.linalg.norm(np.array([U,V,W])-ref)
    if best is None or dd<best[1]: best=(rv,dd,U,V,W)
for rv in [-9.0,-8.0,-7.0,-6.0, best[0]]:
    U,V,W=uvw(T['ra'],T['dec'],T['plx'],T['pmra'],T['pmdec'],rv); uv.append((f'target rv={rv:.2f}',rv,U,V,W))
    print(f"target (assumed rv {rv:6.2f})                         U={U:6.2f} V={V:6.2f} W={W:6.2f}  |dUVW| vs Alcor-HGCA = {np.linalg.norm(np.array([U,V,W])-ref):.2f}")
print('best rv for target to match Alcor HGCA UVW: %.2f km/s, residual %.2f km/s'%(best[0],best[1]))
pd.DataFrame(uv,columns=['object','rv_used','U','V','W']).to_csv('data/uvw.csv',index=False)
