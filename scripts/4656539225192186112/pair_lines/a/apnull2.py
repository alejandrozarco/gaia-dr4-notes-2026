import sys; sys.path.insert(0,sys.argv[1]); from engine import *
z=np.load('out/apnull.npz'); 
class A: pass
s=A(); s.t=np.array([2458506.537]); s.n=1; g0=np.load('out/gb_apo.npz')
def free(G,b):      # any two velocities, at least 14 km/s from the giant and 10 apart
    d=np.maximum(np.diag(G).astype(float),1e-9); D,la,lb=two(d[:,None],d[None],G,b[:,None],b[None]); w=np.abs(U)>14; D=np.where(w[:,None]&w[None]&(np.abs(U[:,None]-U[None])>10),D,0); p,q=np.unravel_index(D.argmax(),D.shape); return D[p,q],U[p],U[q],la[p,q],lb[p,q]
R=[];F=[];F20=[]
for i in range(len(z['m'])):
    G,b=z['G_10_%d'%i],z['b_10_%d'%i]; R.append((scan([s],[(G,b)],2)[0],scan([s],[(z['G_20_%d'%i],z['b_20_%d'%i])],1)[0])); F.append(free(G,b))
R=np.array(R);F=np.array(F); f=free(g0['G_5000_10'],g0['b_5000_10']); t=(scan([s],[(g0['G_5000_10'],g0['b_5000_10'])],2)[0],scan([s],[(g0['G_5000_20'],g0['b_5000_20'])],1)[0])
print('target: D2 %.1f D1 %.1f, free pair D %.1f at %.0f %.0f shares %.3f %.3f'%(t+f)); print('field giants',len(R),'D2: median %.1f 95%% %.1f max %.1f, at least the target %d'%(np.median(R[:,0]),np.percentile(R[:,0],95),R[:,0].max(),(R[:,0]>=t[0]).sum()),'| D1 median %.1f max %.1f'%(np.median(R[:,1]),R[:,1].max())); print('free pair: median %.1f 95%% %.1f max %.1f, at least the target %d'%(np.median(F[:,0]),np.percentile(F[:,0],95),F[:,0].max(),(F[:,0]>=f[0]).sum()),'highest',np.round(F[np.argsort(-F[:,0])[:6]],3).tolist())
