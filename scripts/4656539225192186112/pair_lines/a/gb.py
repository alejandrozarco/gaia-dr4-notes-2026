"""gb.py SET: compute and store G, b for all template variants and displaced templates (b and G at displacement for the main one)."""
import sys; sys.path.insert(0,sys.argv[1]); from sets import *; import time
which=sys.argv[2]; V=[(5000,10),(5000,20),(4500,10),(4500,20),(5500,10),(5500,20)]
if which=='cor': o=Cor()
elif which=='rvs': o=Rvs()
else:
    from apset import *; from astropy.io import fits
    h=fits.open(S+'dl/asStar-dr17-2M04261982-6748234.fits'); y,w=norm(h[1].data[0],h[2].data[0],h[3].data[0]); L=ApLib(S+'dl/apfield.pkl'); o=Ap(y,w,L); print('library',L.n,'scale',o.sc,'pixels',(o.W>0).sum())
out={}
for T,vs in V: G,b=o.ds.pair(o.bank(T,vs)); out['G_%d_%d'%(T,vs)]=G; out['b_%d_%d'%(T,vs)]=b; print(which,T,vs,time.ctime(),flush=True)
np.savez(S+'out/gb_%s.npz'%which,t=np.asarray(o.ds.t,float),n=o.ds.n,**out)
off=[s*x for x in np.linspace(300,1500,20) for s in(1,-1)]; d={'off':off}
cy=cycles(o.ds.t); W=o.ds.W; wt=np.maximum(W.sum(0),1e-9); mr=(o.ds.sq*o.ds.R).sum(0)/np.sqrt(wt) if o.ds.common else 0*wt
def models(T,vs,off,K,s):      # K x n x px whitened, nuisance removed, common mean taken out
    u=rel(o.ds,.636,s,K)+off; out=np.zeros((len(K),o.ds.n,o.ds.p),'f4')
    import engine,sets
    for j in range(o.ds.n):
        B=o.bank(T,vs,uu=u[:,j]); out[:,j]=o.ds.pj(j,B)
    return out
def mm(Z): return (Z*(o.ds.sq/np.sqrt(wt)).astype('f4')).sum(1) if o.ds.common else np.zeros((len(Z),o.ds.p),'f4')
def Aof(Za,Zb):
    a=Za.reshape(len(Za),-1); b=Zb.reshape(len(Zb),-1); r=o.ds.R.ravel(); Ma,Mb=mm(Za),mm(Zb)
    return (a*a).sum(1)[:,None]-(Ma*Ma).sum(1)[:,None],((b*b).sum(1)-(Mb*Mb).sum(1))[None],a@b.T-Ma@Mb.T,(a@r-Ma@mr)[:,None],(b@r-Mb@mr)[None]
for vs in (10,20):
    R={2:[],1:[]}
    for f in [0.]+off:
        R[2].append(Aof(models(5000,vs,f,KA2,cy/2),models(5000,vs,f,KA2,cy/2+.5))); R[1].append(Aof(models(5000,vs,f,KA1,cy+.5),models(5000,vs,f,KB1,cy)))
    for h in R:
        for k in range(5): d['A%d_%d_%d'%(h,vs,k)]=np.array([r[k] for r in R[h]])
    print(which,'disp',vs,time.ctime(),flush=True)
np.savez(S+'out/disp_%s.npz'%which,**d); print('END',time.ctime())
