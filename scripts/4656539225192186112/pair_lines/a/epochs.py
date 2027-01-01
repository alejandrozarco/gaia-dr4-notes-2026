"""epochs.py: per epoch, share error and significance of the two lines at the predicted places, and the best free pair of velocities per epoch"""
import sys; sys.path.insert(0,sys.argv[1]); src=open(sys.argv[1]+'/main2.py').read().split("print('=== real clock')")[0]; sys.argv=[0,sys.argv[1],'cor,apo,rvs','0']; exec(src)
V='5000_10'; Ka,Kb=78.,76.; tot={}
for s in sets:
    c=cycles(s.t)/2; G=s.G[V]; b=s.b[V]
    for j in range(s.n):
        k=slice(j*NU,(j+1)*NU); g=G[k,k].astype(float); x=b[k]; r=vpair(s.t[j])-v1(s.t[j]); u=(r+Ka*np.sin(2*np.pi*c[j]),r-Kb*np.sin(2*np.pi*c[j])); i,m=[int(round((q-U[0])/DU)) for q in u]
        z=x/np.sqrt(np.maximum(np.diag(g),1e-9)); a=x/np.maximum(np.diag(g),1e-9); w=np.abs(U)>14; D,la,lb=two(np.diag(g)[:,None],np.diag(g)[None],g,x[:,None],x[None]); D=np.where(w[:,None]&w[None]&(np.abs(U[:,None]-U[None])>10),D,0) ; p,q=np.unravel_index(D.argmax(),D.shape)
        if s.name!='rvs' or True: print('%-4s %.3f c2 %.3f | predicted u %4.0f %4.0f : z %5.1f %5.1f share %.3f %.3f | free best pair u %4.0f %4.0f D %5.1f (at prediction %5.1f)'%(s.name,s.t[j],c[j]%1,*u,z[i],z[m],a[i],a[m],*sorted((U[p],U[q])),D[p,q],two(g[i,i],g[m,m],g[i,m],x[i],x[m])[0]))
# common shift and q: profile of D
print('zero point and outer mass ratio')
def gen(Ka,Kb,q,z0,h=2,dp=0.):
    A=[0]*5
    for s in sets:
        c=cycles(s.t)/2+dp; r=z0+vpair(s.t,q)-v1(s.t); ia=paths(s,(r+Ka*np.sin(2*np.pi*c))[None])[0]; ib=paths(s,(r-Kb*np.sin(2*np.pi*c))[None])[0]; G=s.G[V]; b=s.b[V]
        for k,v in enumerate((G[np.ix_(ia,ia)].sum(),G[np.ix_(ib,ib)].sum(),G[np.ix_(ia,ib)].sum(),b[ia].sum(),b[ib].sum())): A[k]=A[k]+float(v)
    return A
import itertools
def D0(*a,**k): return [float(np.ravel(x)[0]) for x in two(*[np.array([x]) for x in gen(*a,**k)])]
if __name__=='__main__':
    for q in (.4,.5,.55,.6,.636,.68,.73,.8): print(q,[round(D0(78,76,q,z)[0],1) for z in range(-8,9,2)])
    print('phase offset',[(round(d,2),round(D0(78,76,.6,0,dp=d)[0],1)) for d in np.arange(-.06,.061,.01)])
    B=max((D0(ka,kb,q,z)[0],ka,kb,q,z) for ka in range(70,88,2) for kb in range(68,86,2) for q in (.5,.55,.6,.65,.7) for z in (-4,-2,0,2,4)); print('best free zero point',B)
