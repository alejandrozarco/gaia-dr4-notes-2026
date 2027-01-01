"""engine.py: pair normal matrix G and vector b on a velocity grid, per data set; grid scans. Velocities u are relative to the giant."""
import sys,os,numpy as np
from orbit import *
DU=2.; U=np.arange(-200.,200.1,DU); NU=len(U)
def smooth(y,w,n):
    from scipy.ndimage import uniform_filter1d as f
    a=f(y*w,n,axis=-1,mode='nearest'); b=f(w,n,axis=-1,mode='nearest'); return a/np.maximum(b,1e-12)
class DS:
    """Y,W: epochs x pixels in the giant's frame. NUI(j): nuisance vectors (k x px) of epoch j. s2: variance of the common deviation from the mean model (inf = free mean; None = no common part)."""
    def __init__(s,name,Y,W,t,NUI,common=True):
        s.name=name; s.n,s.p=Y.shape; s.t=np.asarray(t,float); s.common=common; s.W=np.array(W,float); s.Q=[]
        for j in range(s.n):
            A=NUI(j)*np.sqrt(s.W[j]); q,r=np.linalg.qr(A.T); k=np.abs(np.diag(r))>1e-6*np.abs(np.diag(r)).max(); s.Q.append(q[:,k])
        s.sq=np.sqrt(s.W); s.R=s.op([Y[j] for j in range(s.n)]); s.scale=1.
    def pj(s,j,a):      # whitened, nuisance removed; a: (..., px)
        z=a*s.sq[j]; return z-(z@s.Q[j])@s.Q[j].T
    def op(s,l): return np.array([s.pj(j,l[j]) for j in range(s.n)])
    def noise_scale(s):
        """robust scatter of the residual without a pair, per epoch, corrected for the common mean"""
        wt=s.W.sum(0); m=(s.sq*s.R).sum(0)/np.maximum(wt,1e-9) if s.common else 0*wt; out=[]
        for j in range(s.n):
            k=s.W[j]>0; lev=s.W[j]/np.maximum(wt,1e-9) if s.common else 0*wt; r=(s.R[j]-s.sq[j]*m)[k]/np.sqrt(np.maximum(1-lev[k],.05)); out.append(1.4826*np.median(np.abs(r)))
        return np.array(out)
    def pair(s,TB):
        """TB: NU x px bank (template moved by u, giant frame). -> G (n NU)^2, b"""
        N=s.n*NU; Z=np.array([s.pj(j,TB) for j in range(s.n)],'f4')          # n x NU x px
        wt=np.maximum(s.W.sum(0),1e-9); G=np.zeros((N,N),'f4'); b=np.zeros(N)
        if s.common:
            M=(Z*(s.sq/np.sqrt(wt)).astype('f4')[:,None,:]).reshape(N,s.p); G=-(M@M.T); mr=(s.sq*s.R).sum(0)/np.sqrt(wt); b=-(M@mr)
        for j in range(s.n):
            k=slice(j*NU,(j+1)*NU); G[k,k]+=Z[j]@Z[j].T; b[k]+=Z[j]@s.R[j]
        return G,b
    def bvec(s,Y,TB):
        R=s.op(Y); wt=np.maximum(s.W.sum(0),1e-9); mr=(s.sq*R).sum(0)/wt if s.common else 0*wt; return np.concatenate([s.pj(j,TB)@(R[j]-s.sq[j]*mr) for j in range(s.n)])
def paths(ds,dva):      # relative velocity per path and epoch -> lattice indices
    i=np.rint((dva-U[0])/DU).astype(int); return np.clip(i,0,NU-1)+np.arange(ds.n)*NU
KA2=np.arange(50.,100.1,2.); KA1=np.arange(30.,120.1,2.); KB1=np.arange(60.,160.1,2.)
def rel(ds,q,ph,K):      # pair centre minus giant plus K sin(2 pi ph)
    return (vpair(ds.t,q)-v1(ds.t))[None]+np.asarray(K)[:,None]*np.sin(2*np.pi*ph)[None]
def two(Ga,Gb,Gab,ba,bb):
    """best non-negative pair of shares; arrays broadcast -> D, la, lb"""
    det=Ga*Gb-Gab**2; det=np.where(det<1e-6*Ga*Gb,np.inf,det); la=(Gb*ba-Gab*bb)/det; lb=(Ga*bb-Gab*ba)/det; D=la*ba+lb*bb
    a1=np.maximum(ba,0)/Ga; b1=np.maximum(bb,0)/Gb; Da=a1*np.maximum(ba,0); Db=b1*np.maximum(bb,0); ok=(la>=0)&(lb>=0)&np.isfinite(det)
    s=Da>=Db; return np.where(ok,D,np.where(s,Da,Db)),np.where(ok,la,np.where(s,a1,0)),np.where(ok,lb,np.where(s,0,b1))
def accum(sets,GB,q,pha,phb,Ka,Kb):
    """sets: list of DS, GB: list of (G,b). pha/phb functions t-> phase with sign"""
    A=[0]*5
    for d,(G,b) in zip(sets,GB):
        ia=paths(d,rel(d,q,pha(d),Ka)); ib=paths(d,rel(d,q,phb(d),Kb))
        Sa=G[ia[:,:,None],ia[:,None,:]].sum((1,2)).astype(float); Sb=G[ib[:,:,None],ib[:,None,:]].sum((1,2)).astype(float)
        # cross: sum over epochs j,k of G[ia_j, ib_k]
        C=np.zeros((len(Ka),len(Kb)))
        for j in range(d.n):
            g=G[ia[:,j]]                       # Ka x N
            C+=g[:,ib].sum(-1) if d.n<40 else 0
        for k,x in enumerate((Sa[:,None],Sb[None],C,b[ia].sum(1)[:,None],b[ib].sum(1)[None])): A[k]=A[k]+x
    return A
def scan(sets,GB,hyp,shift=0.,P=None,qs=(.636,)):
    """hyp 2: two stars +-K sin(2 pi c2); hyp 1: bright star -K_A sin(2 pi c1), other +K_B. shift: phase offset (null). P: other period (null)."""
    best=(-1,)
    for q in qs:
        if P is None: c=(lambda d:cycles(d.t)/2+shift) if hyp==2 else (lambda d:cycles(d.t)+shift)
        else: c=lambda d:(d.t-2458000.)/P+shift
        if hyp==2: A=accum(sets,GB,q,c,lambda d:c(d)+.5,KA2,KA2); Ka,Kb=KA2,KA2
        else: A=accum(sets,GB,q,lambda d:c(d)+.5,c,KA1,KB1); Ka,Kb=KA1,KB1
        D,la,lb=two(*A); i=np.unravel_index(int(np.argmax(D)),D.shape)
        if D[i]>best[0]: best=(float(D[i]),float(Ka[i[0]]),float(Kb[i[1]]),float(la[i]),float(lb[i]),q)
    return best
def Dat(sets,GB,hyp,Ka,Kb,q=.636,shift=0.):
    c=(lambda d:cycles(d.t)/2+shift) if hyp==2 else (lambda d:cycles(d.t)+shift)
    A=accum(sets,GB,q,c if hyp==2 else (lambda d:c(d)+.5),(lambda d:c(d)+.5) if hyp==2 else c,np.array([Ka]),np.array([Kb])); D,la,lb=two(*A); Ga,Gb,Gab=[float(np.ravel(x)[0]) for x in A[:3]]; r=1-Gab**2/Ga/Gb
    return float(D[0,0]),float(la[0,0]),float(lb[0,0]),1/np.sqrt(Ga*r),1/np.sqrt(Gb*r)
