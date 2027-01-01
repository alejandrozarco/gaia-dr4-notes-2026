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
alt={'rvs row':O,'Orbital + SB1 K,g':dict(P=864.2367,e=.22128,w=247.5625*D2,Tp=R+404.8008,K=18.60,g=143.80),'SB1':dict(P=859.389,e=.14804,w=247.155*D2,Tp=R+401.1897,K=18.604,g=143.796)}
for t in (2461410.6,2461440.6,2461470.6,2461500.6,2461520.6): print(Time(t,format='jd').iso[:10],{k:round(float(vg(t,**o)),1) for k,o in alt.items()},'draws %.1f +- %.1f'%pred(t)[2][0])
star=SkyCoord(66.58264*u.deg,-67.80634*u.deg); L=EarthLocation.from_geodetic(-70.40*u.deg,-24.63*u.deg,2635*u.m)
print('NIGHTS (Paranal; sun < -15 deg, airmass < 2.0): times when |sin(2 pi c2)| > 0.97, UT; velocities at the middle')
for day in np.arange(2461406.5,2461526.5):       # 0 h UT 2027-01-06 on
    t=day-.05+np.arange(0,.55,1/144.); tt=Time(t,format='jd'); fr=AltAz(obstime=tt,location=L); alt_=star.transform_to(fr).alt.deg; sun=get_sun(tt).transform_to(fr).alt.deg; b=t+tt.light_travel_time(star,location=L).jd+69.2/86400
    k=(sun<-15)&(alt_>30)&(abs(np.sin(np.pi*cyc(b)))>.97)
    if k.sum()<3: continue
    m=np.where(k)[0]; j=m[len(m)//2]; c,dc,p=pred(b[j]); print(Time(t[m[0]],format='jd').iso[:16],'-',Time(t[m[-1]],format='jd').iso[11:16],'mid',tt[j].iso[11:16],'BJD %.3f c2 %.3f+-%.4f alt %.0f'%(b[j],c,dc,alt_[j]),'| giant %.1f+-%.1f centre %.1f+-%.1f star1 %.1f+-%.1f star2 %.1f+-%.1f'%tuple(x for y in p for x in y))
# other models at the same moment (c1 = 0.5)
print('separation of the two stars at half a cycle after the eclipse if P = 1.8428 d')
for f in ('post_main_A1_1','post_main_A1_2','post_aphys_k2_0.003-0.04_3'):
    x=np.load('../phys/out/%s.npz'%f); e,w=x['e'],x['w']; Mt=x['Ma']+x['Mb']; w=w+(x['wd']*5*D2 if 'wd' in x.files else 0)      # omega drift: 5 years on, sign as fitted
    n0=np.pi/2-w; E=2*np.arctan2(np.sqrt(1-e)*np.sin(n0/2),np.sqrt(1+e)*np.cos(n0/2)); Mc=E-e*np.sin(E); Kt=2*np.pi*x['a']*695700/(1.8428077*86400)/np.sqrt(1-e*e)
    out=[]
    for c1 in (.45,.5,.55):
        M=Mc+2*np.pi*c1; E=M+0.
        for _ in range(60): E=E-(E-e*np.sin(E)-M)/(1-e*np.cos(E))
        n=2*np.arctan2(np.sqrt(1+e)*np.sin(E/2),np.sqrt(1-e)*np.cos(E/2)); out.append(np.percentile(abs(Kt*(np.cos(n+w)+e*np.cos(w))),[50,95,99]).round(0))
    print(f,'e median %.2f'%np.median(e),'|dv| median, 95, 99 % at c1 .45 .5 .55',*out)
print('3.69 d: |dv| at c2 .25 = 154; .225/.275:',154*np.cos(.05*np.pi))
