"""velocities of giant and both stars of the pair in Jan-Apr 2027; night windows at Paranal/La Silla; separation in the 1.84-d alternatives"""
import json,numpy as np
from astropy.time import Time; from astropy.coordinates import SkyCoord,EarthLocation,AltAz,get_sun; import astropy.units as u
from astropy.utils import iers; iers.conf.auto_download=False; iers.conf.auto_max_age=None; iers.conf.iers_degraded_accuracy='ignore'
rng=np.random.default_rng(1); C=299792.458
def nu(t,P,e,Tp):
    M=np.mod(2*np.pi*(t-Tp)/P,2*np.pi); E=M+0.
    for _ in range(60): E=E-(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    return 2*np.arctan2(np.sqrt(1+e)*np.sin(E/2),np.sqrt(1-e)*np.cos(E/2))
def vg(t,P,e,w,Tp,K,g): return g+K*(np.cos(nu(t,P,e,Tp)+w)+e*np.cos(w))
def dl(t,P,e,w,Tp,K): n=nu(t,P,e,Tp); return K*P*86400*np.sqrt(1-e*e)/2/np.pi*(1-e*e)/(1+e*np.cos(n))*np.sin(n+w)/C/86400
R=2457936.875; D2=np.pi/180
O=dict(P=865.605,e=.216267,w=243.1934*D2,Tp=R+397.36370,K=18.8641,g=144.1782)
N=200000                                    # draws of the rvs_two_body_orbit row (gamma-K correlation .527), Tp-omega correlated through mean longitude
Pd=rng.normal(O['P'],1.0736,N); ed=rng.normal(O['e'],.00883,N); z=rng.normal(size=N); wd=O['w']+2.118*D2*z
Td=O['Tp']+5.074*(.95*z+np.sqrt(1-.95**2)*rng.normal(size=N)); a=rng.normal(size=N); Kd=O['K']+.7373*a; gd=O['g']+.7367*(.527*a+np.sqrt(1-.527**2)*rng.normal(size=N))
T=np.array([2458375.8681,2458376.8137,2458378.8763,2458397.7961,2458408.8790,2458424.6722,2458459.6158,2458460.5508,2458506.5370]); V=np.array([142.65,142.69,143.07,146.95,148.83,151.56,156.31,156.53,160.14]); S=np.array([.3]*8+[.4])   # generous, zero points
chi=sum(((vg(t,Pd,ed,wd,Td,Kd,gd)-v)/s)**2 for t,v,s in zip(T,V,S)); W=np.exp(-.5*(chi-chi.min())); W/=W.sum(); print('effective draws %.0f'%(1/(W**2).sum())); i=rng.choice(N,20000,p=W)
Pd,ed,wd,Td,Kd,gd=(x[i] for x in(Pd,ed,wd,Td,Kd,gd)); q=rng.normal(.636,.07,20000); K1=rng.normal(76,1.5,20000); K2=rng.normal(78,2,20000); M1=rng.normal(0,1,20000)
d=json.load(open('data/4656539225192186112/05_tess_per_sector_fits.json')); s=d['pdc']['sectors']; PE=d['P']; T0=2457000+d['T0']
ts=np.array([2451545+(x['year']-2000)*365.25 for x in s]); of=np.array([x['tc_offset_min'] for x in s]); er=np.array([x['tc_offset_err_min'] for x in s])
o5=(O['P'],O['e'],O['w'],O['Tp'],O['K']); A=np.c_[np.ones(len(ts)),(ts-T0)/1000,dl(ts,*o5)*1440]; cf=np.linalg.lstsq(A/er[:,None],of/er,rcond=None)[0]; cov=np.linalg.inv((A/er[:,None]).T@(A/er[:,None])); print('clock',cf,np.diag(cov)**.5)
def cyc(t,c=cf): return (t-T0-(c[0]+c[1]*(t-T0)/1000+c[2]*dl(t,*o5)*1440)/1440)/PE
cs=rng.multivariate_normal(cf,cov,20000)
def pred(t):
    c=cyc(t)/2; dc=np.array([(x[0]+x[1]*(t-T0)/1000+x[2]*dl(t,*o5)*1440) for x in cs[:4000]]).std()/1440/PE/2
    g=vg(t,Pd,ed,wd,Td,Kd,gd); vc=gd-q*(g-gd); ph=2*np.pi*(c+dc*M1); v1=vc-K1*np.sin(ph); v2=vc+K2*np.sin(ph)
    return c%1,dc,[(x.mean(),x.std()) for x in (g,vc,v1,v2)]
print('check at APOGEE',pred(2458506.5370))
star=SkyCoord(66.58264*u.deg,-67.80634*u.deg); L=EarthLocation.from_geodetic(-70.40*u.deg,-24.63*u.deg,2635*u.m)
print('UTC, BJD, c2, alt | giant, star1, star2 (+-), separation | separation if circular 1.8428 d (M 1.46)')
for x in ('2027-01-16 02:30','2027-01-21 02:30','2027-02-07 02:30','2027-02-12 02:00','2027-03-03 01:30','2027-03-08 01:00','2027-03-16 01:00','2027-03-21 00:40','2027-04-07 00:20','2027-04-12 00:10'):
    tt=Time(x); fr=AltAz(obstime=tt,location=L); al=star.transform_to(fr).alt.deg; sun=get_sun(tt).transform_to(fr).alt.deg; b=tt.jd+tt.light_travel_time(star,location=L).jd+69.2/86400; c,dc,p=pred(b); g,vc,v1,v2=p
    print(x,'%.3f %.3f alt %.0f sun %.0f | %.1f+-%.1f | %.1f+-%.1f | %.1f+-%.1f | centre %.1f+-%.1f | sep %.0f | %.0f'%(b,c,al,sun,g[0],g[1],v1[0],v1[1],v2[0],v2[1],vc[0],vc[1],abs(v1[0]-v2[0]),197*abs(np.sin(2*np.pi*(cyc(b)%1)))))
