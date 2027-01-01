"""sets.py: build the data sets and their banks."""
import os,sys,numpy as np
from engine import *; import tmpl
from tmpl import logspec
S=os.environ.get('SPECDIR','work/spec/')
def air2vac(lam):
    s2=(1e4/lam)**2; n=1+8.336624212083e-5+2.408926869968e-2/(130.1065924522-s2)+1.599740894897e-4/(38.92568793293-s2); return lam*n
def bankx(X,T,vs,fw,lo,hi,vac,off=0.,g='4.5',uu=None):
    """template bank on ln-lambda grid X (giant frame), rows = U (+off)"""
    x,y=logspec(T,lo,hi,1.,vs,fw,g)
    if vac: x=np.log(air2vac(np.exp(x)))
    return np.array([np.interp(X-(u+off)/CC,x,y) for u in (U if uu is None else uu)])
HP=151        # running mean of the CORALIE spectra: 151 x 2 km/s
class Cor:
    def __init__(s,f='out/cor.npz',Y=None,scale=True):
        z=np.load(S+f); s.X=z['x']; s.v=z['v']; s.t=z['t']; W=z['W'].astype(float); s.Y0=z['Y'].astype(float) if Y is None else Y; s.g=(W>0).astype(float); s.setup(W,1.)
        if scale:
            for i in range(2): sc=s.ds.noise_scale(); W=W/sc[:,None]**2; s.setup(W,sc)
            s.sc=sc
    def hp(s,a,j=None): return a-smooth(a,np.broadcast_to(s.g[j],a.shape),HP)
    def setup(s,W,sc):
        Yh=np.array([s.hp(s.Y0[j],j) for j in range(len(W))]); m=(W*Yh).sum(0)/np.maximum(W.sum(0),1e-9); m2=(W*s.Y0).sum(0)/np.maximum(W.sum(0),1e-9); d1=np.gradient(m2); s.mean=m2; s.W=W
        L=(s.X-s.X.mean())/(s.X[-1]-s.X[0])*2; N=np.array([m,m*L,m*L*L,m-m2,d1,np.gradient(d1),np.ones_like(L)]); s.ds=DS('CORALIE',Yh,W,s.t,lambda j:N)
    def bank(s,T,vs,off=0.,uu=None): B=bankx(s.X,T,vs,4.5,4640,6920,False,off,uu=uu); g=(s.W.sum(0)>0).astype(float); return B-smooth(B,np.broadcast_to(g,B.shape),HP)
class Rvs:
    X0=np.log(np.arange(961)*.25+8460.)
    def __init__(s,file='dl/rvs_target.fits',v=None,t=None):
        from astropy.io import fits
        h=fits.open(S+file if not file.startswith('/') else file)[1].data; o=np.argsort(h['obs_time_rv']); F=np.array([np.array(h['flux'][i],float) for i in o]); E=np.array([np.array(h['flux_error'][i],float) for i in o]); s.t=np.asarray(h['obs_time_rv'],float)[o]+2455197.5 if t is None else t; s.v=v1(s.t) if v is None else v
        s.F=F; W=np.where(np.isfinite(F)&np.isfinite(E)&(E>0),1/np.where(E>0,E,1)**2,0.); n=len(F)
        # finer common grid in the giant frame: 5 km/s; linear interpolation of the data
        s.X=np.arange(np.log(8470.),np.log(8695.),4.4/CC); lamobs=lambda j:s.X+s.v[j]/CC
        s.Y0=np.array([np.interp(lamobs(j),s.X0,np.where(W[j]>0,F[j],1.)) for j in range(n)]); iv=np.array([np.interp(lamobs(j),s.X0,W[j]) for j in range(n)]); mk=np.array([np.interp(lamobs(j),s.X0,(W[j]>0).astype(float),left=0,right=0)>.99 for j in range(n)]); W=np.where(mk,iv,0)*(4.4/8.735)
        for it in range(4):
            s.setup(W); sc=s.ds.noise_scale(); W=W/sc[:,None]**2; z=np.abs(s.ds.R-s.ds.sq*((s.ds.sq*s.ds.R).sum(0)/np.maximum(W.sum(0),1e-9))) if it<3 else 0; W=np.where(z>5,0,W) if it in(1,2) else W
        s.setup(W); s.sc=np.sqrt(1/np.median(W,1))
    def setup(s,W):
        m=(W*s.Y0).sum(0)/np.maximum(W.sum(0),1e-9); d=np.gradient(m); L=(s.X-s.X.mean())/(s.X[-1]-s.X[0])*2; s.W=W; s.mean=m; N=np.array([np.ones_like(L),m,m*L,m*L**2,m*L**3,d]); s.ds=DS('RVS',s.Y0-m,W,s.t,lambda j:N)
    def bank(s,T,vs,off=0.,uu=None): return bankx(s.X,T,vs,25.4,8400,8770,True,off,uu=uu)
