"""main.py: the test of rule.txt. argument 2 = sets, 3 = number of null draws"""
import sys; sys.path.insert(0,sys.argv[1]); from engine import *; import time
S='work/spec/out/'; rng=np.random.default_rng(31)
class T:
    def __init__(s,k):
        z=np.load(S+'gb_%s.npz'%k); s.t=z['t']; s.n=int(z['n']); s.name=k; s.G={x[2:]:z[x].astype('f4') for x in z.files if x[:2]=='G_'}; s.b={x[2:]:z[x] for x in z.files if x[:2]=='b_'}
        s.G,s.b=({v:g*np.float32(.30) for v,g in s.G.items()},{v:g*.30 for v,g in s.b.items()}) if k=='rvs' else (s.G,s.b) #={v:g*np.float32(.30) for v,g in s.G.items()}; s.b={v:g*.30 for v,g in s.b.items()}
names=sys.argv[2].split(','); NN=int(sys.argv[3]); sets=[T(k) for k in names]
def gb(v,ss=sets): return [(s.G[v],s.b[v]) for s in ss]
def line(tag,r): print('%-34s D %7.1f  K_a %3.0f K_b %3.0f  shares %.4f %.4f  q %.3f'%((tag,)+tuple(r)),flush=True)
print('=== real clock'); 
for v in ('5000_10','5000_20','4500_10','4500_20','5500_10','5500_20'):
    for h in (2,1): line('H%d %s joint'%(h,v),scan(sets,gb(v),h,qs=(.55,.636,.73)))
print('=== per set, main templates')
R2=scan(sets,gb('5000_10'),2); R1=scan(sets,gb('5000_20'),1)
for s in sets:
    for h,v,R in ((2,'5000_10',R2),(1,'5000_20',R1)):
        line('H%d %s %s own best'%(h,v,s.name),scan([s],gb(v,[s]),h)); d=Dat([s],gb(v,[s]),h,R[1],R[2]); print('      at the joint solution: D %.1f shares %.4f+-%.4f %.4f+-%.4f'%(d[0],d[1],d[3],d[2],d[4]))
print('joint D2 (main) %.1f, D1 (main) %.1f, difference %.1f'%(R2[0],R1[0],R2[0]-R1[0]))
print('=== null (a) random clock, (b) wrong periods; n',NN,time.ctime(),flush=True)
A={2:[],1:[]};B={2:[],1:[]}; sh=rng.random(NN); per=rng.uniform(1.2,8,NN)
for i in range(NN):
    for h,v in ((2,'5000_10'),(1,'5000_20')): A[h].append(scan(sets,gb(v),h,shift=sh[i])); B[h].append(scan(sets,gb(v),h,shift=sh[i],P=per[i]))
for h in (2,1):
    R={2:R2,1:R1}[h]
    a=np.array([x[0] for x in A[h]]); far=(np.minimum(sh%1 if h==1 else sh%.5,1-sh%1 if h==1 else .5-sh%.5)>.05); b=np.array([x[0] for x in B[h]])
    print('H%d null a: median %.1f 99%% %.1f max %.1f, at least the real D: %d of %d | away from the real clock (>0.05): 99%% %.1f max %.1f n %d'%(h,np.median(a),np.percentile(a,99),a.max(),(a>=R[0]).sum(),NN,np.percentile(a[far],99),a[far].max(),far.sum()))
    print('H%d null b: median %.1f 99%% %.1f max %.1f at P %.4f, at least the real D: %d'%(h,np.median(b),np.percentile(b,99),b.max(),per[b.argmax()],(b>=R[0]).sum()))
np.savez(S+'main2_null_%s.npz'%'_'.join(names),sh=sh,per=per,A2=A[2],A1=A[1],B2=B[2],B1=B[1])
import os
names=[k for k in names if os.path.exists(S+'disp_%s.npz'%k)]; print('=== null (c) displaced templates, sets',names)
for h,vs in ((2,10),(1,20)) if names else ():
    X=[0]*5
    for s in names:
        z=np.load(S+'disp_%s.npz'%s); 
        for k in range(5): X[k]=X[k]+z['A%d_%d_%d'%(h,vs,k)]*(.30 if s=='rvs' else 1)
    D,la,lb=two(*X); m=D.reshape(len(D),-1).max(1); print('H%d undisplaced %.1f; displaced: median %.1f max %.1f of %d'%(h,m[0],np.median(m[1:]),m[1:].max(),len(m)-1),np.round(np.sort(m[1:])[-5:],1))
