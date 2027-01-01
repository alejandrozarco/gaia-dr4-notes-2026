"""own matched filter for the CORALIE set"""
import sys; sys.path.insert(0,"work/skept_spec/code")
from kin import *; from tm import tpl; from scipy.ndimage import uniform_filter1d
B0='work/skept_spec/'; DU=2.; U=np.arange(-220,220.1,DU); NU=len(U); HW=121
z=np.load(B0+'out/cor.npz'); X=z['X'];O=z['O'];t=z['t'];Y0=z['Y'];W0=z['W'].copy(); n=len(t); bo=np.flatnonzero(np.r_[True,np.diff(O)!=0]); be=np.r_[bo[1:],len(O)]; dv=(vc(t)-vg(t))
def hp(a,w):
    o=np.empty_like(a)
    for p,q in zip(bo,be):
        g=(w[p:q]>0).astype(a.dtype); o[...,p:q]=a[...,p:q]-uniform_filter1d(a[...,p:q]*g,HW,axis=-1,mode='nearest')/np.maximum(uniform_filter1d(g,HW,mode='nearest'),1e-3)
    return o
class Eng:
    def __init__(s,Y=None,W=None,cells=None):
        s.W=(W0.copy() if W is None else W.copy()); Y=Y0 if Y is None else Y
        if cells is not None: s.W[:,~cells]=0
        ref=W is None
        for it in range(3 if ref else 1):
            wt=np.maximum(s.W.sum(0),1e-12); m=(s.W*Y).sum(0)/wt; d1=np.zeros_like(m);d2=np.zeros_like(m);xx=np.zeros_like(m)
            for p,q in zip(bo,be): d1[p:q]=np.gradient(m[p:q]); d2[p:q]=np.gradient(d1[p:q]); xx[p:q]=np.linspace(-1,1,q-p)
            s.m=m; s.Q=[]
            for j in range(n):
                Qj=[]
                for p,q in zip(bo,be):
                    A=np.c_[np.ones(q-p),m[p:q],m[p:q]*xx[p:q],d1[p:q],d2[p:q],m[p:q]**2]*np.sqrt(s.W[j,p:q])[:,None]; Qj.append(np.linalg.svd(A,full_matrices=False)[0] if (s.W[j,p:q]>0).sum()>50 else np.zeros((q-p,6)))
                s.Q.append(Qj)
            s.sq=np.sqrt(s.W); s.R=np.array([s.pj(j,hp(Y[j],s.W[j])) for j in range(n)]); s.mr=(s.sq*s.R).sum(0)/np.sqrt(wt); s.wt=wt
            if ref and it<2:
                r=s.R-s.sq*(s.mr/np.sqrt(wt)); lev=s.W/wt
                for j in range(n):
                    for p,q in zip(bo,be):
                        k=s.W[j,p:q]>0
                        if k.sum()<50: continue
                        a=r[j,p:q]/np.sqrt(np.maximum(1-lev[j,p:q],.05)); sc=1.4826*np.median(abs(a[k])); s.W[j,p:q]=np.where(abs(a)>5*sc,0,s.W[j,p:q])/sc**2
    def pj(s,j,a):
        o=a*s.sq[j]
        for (p,q),Q in zip(zip(bo,be),s.Q[j]): o[...,p:q]-=(o[...,p:q]@Q)@Q.T
        return o
    def bank(s,T,off=0.):
        x,y=T; TB=np.array([np.interp(X-(u+off)/C,x,y) for u in U],'f4'); g=(s.W.sum(0)>0).astype(float); s.TB=hp(TB,g); N=n*NU; G=np.zeros((N,N),'f4'); Z=[s.pj(j,s.TB.astype('f8')).astype('f4') for j in range(n)]
        M=np.concatenate([Z[j]*(s.sq[j]/np.sqrt(s.wt)).astype('f4') for j in range(n)]); G=-(M@M.T); b=-(M@s.mr)
        for j in range(n): k=slice(j*NU,j*NU+NU); G[k,k]+=Z[j]@Z[j].T; b[k]+=Z[j]@s.R[j]
        s.G,s.b,s.Z=G,b,None; return s
    def bnew(s,Y):    # b for other data with the same weights and bank
        R=np.array([s.pj(j,hp(Y[j],s.W[j])) for j in range(n)]); mr=(s.sq*R).sum(0)/s.wt; return np.concatenate([s.TB@(s.sq[j]*(R[j]-s.sq[j]*mr)-0) for j in range(n)])
def ix(u): return np.clip(np.rint((u-U[0])/DU).astype(int),0,NU-1)+np.arange(u.shape[-1])*NU
def two(Ga,Gb,Gab,ba,bb):
    det=Ga*Gb-Gab**2; ok=det>1e-4*Ga*Gb; det=np.where(ok,det,1); la=(Gb*ba-Gab*bb)/det; lb=(Ga*bb-Gab*ba)/det; ok&=(la>0)&(lb>0); D=la*ba+lb*bb; Da=np.maximum(ba,0)**2/Ga; Db=np.maximum(bb,0)**2/Gb
    return np.where(ok,D,np.maximum(Da,Db)),np.where(ok,la,np.where(Da>Db,ba/Ga,0)),np.where(ok,lb,np.where(Da>Db,0,bb/Gb))
def scan(E,sa,sb,KA,KB,cen=None,b=None,ep=None):
    """sa,sb: sine of each star at each epoch; sum over epochs"""
    ce=dv if cen is None else cen; b=E.b if b is None else b; ep=np.arange(n) if ep is None else np.asarray(ep)
    ia=ix(ce+KA[:,None]*sa)[:,ep]; ib=ix(ce+KB[:,None]*sb)[:,ep]; G=E.G
    Ga=G[ia[:,:,None],ia[:,None]].sum((1,2)).astype(float)[:,None]; Gb=G[ib[:,:,None],ib[:,None]].sum((1,2)).astype(float)[None]; Gab=sum(G[ia[:,j]][:,ib].sum(-1) for j in range(len(ep))).astype(float)
    D,la,lb=two(Ga,Gb,Gab,b[ia].sum(1)[:,None],b[ib].sum(1)[None]); i=np.unravel_index(D.argmax(),D.shape); return D[i],KA[i[0]],KB[i[1]],la[i],lb[i]
K2=np.arange(50,100.1,2); KA1=np.arange(30,120.1,2);KB1=np.arange(60,160.1,2)
S=lambda c:np.sin(2*np.pi*c)
def H2(E,sh=0,**k): c=cyc(t)/2+sh; return scan(E,S(c),-S(c),K2,K2,**k)
def H1(E,sh=0,**k): c=cyc(t)+sh; return max(scan(E,-S(c),S(c),KA1,KB1,**k),scan(E,S(c),-S(c),KA1,KB1,**k))
def fx(r): return 'D %6.1f K %3.0f %3.0f shares %.4f %.4f'%tuple(r)
