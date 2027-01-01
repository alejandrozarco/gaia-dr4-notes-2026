"""library giants left out one at a time, searched as if they were the target (G,b for the main template at v sin i 10 and 20)"""
import sys; sys.path.insert(0,sys.argv[1]); from apset import *; import warnings; warnings.filterwarnings('ignore')
L=ApLib(S+'dl/apfield.pkl'); D={}; m=[]
for i in range(L.n):
    o=Ap(L.y[i],L.w[i],L,ex=i)
    for vs in (10,20): G,b=o.ds.pair(o.bank(5000,vs)); D['G_%d_%d'%(vs,i)]=G; D['b_%d_%d'%(vs,i)]=b
    m.append((o.sc,np.sqrt(np.median(o.W[o.W>0]))))
np.savez(S+'out/apnull.npz',m=np.array(m),**D); print(L.n,np.round(np.median(m,0),2))
