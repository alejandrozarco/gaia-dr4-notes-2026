"""orbit.py: outer orbit (DPAC rvs_two_body_orbit), eclipse clock, phases of every exposure. BJD throughout."""
import json,numpy as np
CC=299792.458; AU=149597870.7; DAY=86400.
OUT=dict(P=865.605,e=0.21627,w=np.radians(243.193),Tp=2457936.875+397.36370,K1=18.864,g=144.178)   # giant; Tp = J2017.5 (JD 2457936.875) + 397.3637 d
PE=1.8428078
import os; D=os.environ.get("NOTE","data/4656539225192186112/")
def nu(t,o=OUT):
    M=2*np.pi*(np.asarray(t,float)-o['Tp'])/o['P']; E=M+0.
    for _ in range(60): E=E-(E-o['e']*np.sin(E)-M)/(1-o['e']*np.cos(E))
    return 2*np.arctan2(np.sqrt(1+o['e'])*np.sin(E/2),np.sqrt(1-o['e'])*np.cos(E/2))
def shape(t,o=OUT): return np.cos(nu(t,o)+o['w'])+o['e']*np.cos(o['w'])
def v1(t,o=OUT): return o['g']+o['K1']*shape(t,o)
def vpair(t,q=0.636,o=OUT): return o['g']-q*o['K1']*shape(t,o)
def ltt1(t,o=OUT):   # light delay (days) of the giant relative to the barycentre
    n=nu(t,o); r=(1-o['e']**2)/(1+o['e']*np.cos(n)); a=o['K1']*o['P']*DAY*np.sqrt(1-o['e']**2)/(2*np.pi); return a*r*np.sin(n+o['w'])/CC/DAY
def clock():
    d=json.load(open(D+"05_tess_per_sector_fits.json")); s=d['pdc']['sectors']; yr=np.array([x['year'] for x in s]); of=np.array([x['tc_offset_min'] for x in s]); er=np.array([x['tc_offset_err_min'] for x in s]); T=2451545.0+(yr-2000)*365.25; T0=2457000.+d['T0']
    A=np.stack([np.ones(len(T)),(T-T0)/1000,ltt1(T)*1440],1); W=1/er; c,_,_,_=np.linalg.lstsq(A*W[:,None],of*W,rcond=None); cov=np.linalg.inv((A*W[:,None]).T@(A*W[:,None])); chi=(((of-A@c)*W)**2).sum()
    return T0,c,cov,chi,len(T)
T0,CK,CKC,CHI,NS=clock()
def cycles(t):
    """number of eclipses since T0 (float) at barycentric time t; whole number = mid-eclipse"""
    t=np.asarray(t,float); return (t-T0-(CK[0]+CK[1]*(t-T0)/1000+CK[2]*ltt1(t)*1440)/1440)/PE
