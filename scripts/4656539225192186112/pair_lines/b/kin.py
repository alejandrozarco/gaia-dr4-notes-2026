"""own orbit and clock"""
import sys; sys.path.insert(0,"work/skept_spec/code")
import json,csv,numpy as np
C=299792.458; N='data/4656539225192186112/'
r=[x for x in csv.DictReader(open(N+'04a_gaia_dr4_rvs_two_body_orbit.csv'))][0]
P=float(r['period']);e=float(r['eccentricity']);w=np.radians(float(r['arg_periastron']));g=float(r['center_of_mass_velocity']);K=float(r['semi_amplitude_primary']);Tp=2457936.875+float(r['t_periastron'])
def ta(t):
    M=np.mod(2*np.pi*(np.asarray(t,float)-Tp)/P,2*np.pi); E=M.copy() if np.ndim(M) else np.array(M)
    for _ in range(200): E=M+e*np.sin(E)
    return np.arctan2(np.sqrt(1-e*e)*np.sin(E),np.cos(E)-e)
def vg(t): n=ta(t); return g+K*(np.cos(n+w)+e*np.cos(w))
def vc(t,q=.636,G=None): G=g if G is None else G; return G-q*(vg(t)-g)
def delay(t):   # giant's own light delay, days
    n=ta(t); a=K*P*86400*np.sqrt(1-e*e)/2/np.pi/np.sin(np.radians(84.5))*np.sin(np.radians(84.5)); return a*(1-e*e)/(1+e*np.cos(n))*np.sin(n+w)/C/86400
d=json.load(open(N+'05_tess_per_sector_fits.json')); P1=d['P']; T0=2457000+d['T0']
s=d['pdc']['sectors']; T=[2451545+(x['year']-2000)*365.25 for x in s]; O=[x['tc_offset_min'] for x in s]; S=[x['tc_offset_err_min'] for x in s]
q9=list(csv.DictReader(open(N+'09_tess_qlp_per_sector_2020_2021.csv')))
T,O,S=map(np.array,(T,O,S)); A=np.c_[np.ones(len(T)),(T-T0)/1000,delay(T)*1440]; cf=np.linalg.lstsq(A/S[:,None],O/S,rcond=None)[0]; cov=np.linalg.inv((A/S[:,None]).T@(A/S[:,None]))
def cyc(t): t=np.asarray(t,float); return (t-T0-(cf[0]+cf[1]*(t-T0)/1000+cf[2]*delay(t)*1440)/1440)/P1
if __name__=='__main__':
    print('fit',cf,np.sqrt(np.diag(cov)),'chi2',(((O-A@cf)/S)**2).sum(),len(T)); print(q9[0])
    for t in (2458375.8681,2458376.8137,2458378.8763,2458397.7961,2458408.8790,2458424.6722,2458459.6158,2458460.5508,2458506.537):
        c=cyc(t); a=78*np.sin(np.pi*c); print('%.4f vg %.2f vc %.2f c1 %.3f c2 %.3f rel %.1f %.1f'%(t,vg(t),vc(t),c%1,c/2%1,vc(t)-vg(t)+a,vc(t)-vg(t)-a))
