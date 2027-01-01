"""apset.py: APOGEE visit as one-epoch data set; giant = mean + principal parts of real field giants."""
import pickle; from sets import *
from scipy.ndimage import gaussian_filter1d
CH=[(230,3280),(3580,6090),(6340,8340)]; NP=8575; XA=np.log(10)*(4.179+6e-6*np.arange(NP)); PX=CC*np.log(10)*6e-6; CHIP=np.full(NP,-1)
for i,(a,b) in enumerate(CH): CHIP[a:b]=i
BAD=sum(1<<b for b in (0,1,2,3,4,5,6,7,12,13)); FW=150/2.3548
def sm(x,g):
    o=np.zeros_like(x,float)
    for a,b in CH: o[...,a:b]=gaussian_filter1d(np.where(g[...,a:b],x[...,a:b],0.),FW,axis=-1,mode='reflect')/np.maximum(gaussian_filter1d(g[...,a:b].astype(float),FW,axis=-1,mode='reflect'),1e-3)
    return o
def norm(f,e,m):
    f=np.asarray(f,float); e=np.asarray(e,float); g=(CHIP>=0)&np.isfinite(f)&np.isfinite(e)&(e>0)&(f>0)&((np.asarray(m).astype('int64')&BAD)==0)
    if g.sum()<4500: return None,None
    for a,b in CH:
        k=g[a:b]
        if k.sum()<500: g[a:b]=False; continue
        r=e[a:b]/np.where(f[a:b]>0,f[a:b],1); g[a:b]&=r<4*np.median(r[k])
    for it in range(3): s=sm(f,g); s=np.where(s>0,s,1); y=f/s-1; g=g&(y<.25)&(y>-.9)
    s=sm(f,g); s=np.where(s>0,s,1); y=np.where(g,f/s-1,0); return y,np.where(g,1/np.maximum(e/s,.003)**2,0.)
class ApLib:
    def __init__(s,pk):
        d=pickle.load(open(pk,'rb')); s.y=[];s.w=[];s.id=[];s.meta=[]
        for x in d:
            y,w=norm(x['flux'][0],x['err'][0],x['mask'][0])
            if y is None: continue
            s.y.append(y);s.w.append(w);s.id.append(x['apogee_id']);s.meta.append({k:x[k] for k in('teff','logg','m_h','snr','telescope','nvisits','vhelio_avg')}); s.meta[-1]['vis']=x['flux'].shape[0]>2
        s.y=np.array(s.y);s.w=np.array(s.w); s.n=len(s.y); med=np.array([np.median(s.y[:,k][s.w[:,k]>0]) if (s.w[:,k]>0).any() else 0 for k in range(NP)]); s.y=np.where(s.w>0,s.y,med)
class Ap:
    """target y,w ; lib: ApLib ; ex: index left out"""
    def __init__(s,y,w,lib,ex=None,nc=14,nn=60,t=2458506.537):
        s.y=y; k=(w>0); o=np.arange(lib.n); r=((lib.y-y)**2*np.minimum(w,1e4)).sum(1)
        if ex is not None: r[ex]=np.inf
        o=np.argsort(r)[:nn]; L=lib.y[o]; mu=L.mean(0); C=L-mu; Uu,Ss,Vt=np.linalg.svd(C*(CHIP>=0),full_matrices=False); 
        # leave-one-out scatter per pixel of the library against its own neighbours
        s2=np.zeros(NP); Rr=[]
        for i in range(len(o)):
            q=np.delete(np.arange(len(o)),i); m=L[q].mean(0); V=np.linalg.svd((L[q]-m)*(CHIP>=0),full_matrices=False)[2][:nc]; B=np.vstack([m,V]); kk=(lib.w[o[i]]>0); c=np.linalg.lstsq(B[:,kk].T,L[i][kk],rcond=None)[0]; Rr.append(np.where(kk,L[i]-c@B,np.nan))
        Rr=np.array(Rr); s.Rr=Rr; s2=(1.4826*np.nanmedian(np.abs(Rr),0))**2; s2=np.where(np.isfinite(s2),s2,1.); s2=np.convolve(s2,np.ones(5)/5,'same')
        W=np.where(k&(CHIP>=0),1/(1/np.maximum(w,1e-9)+s2),0.); H=np.vstack([mu,Vt[:nc]]); d=np.gradient(mu); N=np.vstack([H,d,np.gradient(d)]+[(CHIP==i).astype(float) for i in range(3)]); s.t=[t]
        for it in range(3):
            s.ds=DS('APOGEE',y[None],W[None],s.t,lambda j:N,common=False); sc=s.ds.noise_scale()[0]; z=np.abs(s.ds.R[0])/sc; W=np.where(z>6,0,W)/ (sc**2 if it==0 else 1)
        s.ds=DS('APOGEE',y[None],W[None],s.t,lambda j:N,common=False); s.sc=sc; s.W=W; s.s2=s2
    def bank(s,T,vs,off=0.,uu=None):
        B=bankx(XA,T,vs,11.8,15000,17050,VACH,off,uu=uu); g=np.broadcast_to(CHIP>=0,B.shape); return (B-sm(B,g))*(CHIP>=0)
VACH=True
