"""perio.py (post hoc): free period and phase, K 78/76, equal treatment of all periods; CORALIE + APOGEE"""
import sys; sys.path.insert(0,sys.argv[1]); A1=sys.argv[1]; src=open(A1+'/main2.py').read().split("print('=== real clock')")[0]; sys.argv=[0,A1,'cor,apo','0']; exec(src)
V='5000_10'; f=np.arange(1/8.,1/1.2,1/130./8); ph=np.arange(0,1,.025); out=np.zeros((len(f),len(ph)))
for i,x in enumerate(f):
    A=[0]*5
    for s in sets:
        a=2*np.pi*((s.t-2458420.)*x+ph[:,None]); r=vpair(s.t,.6)-v1(s.t); ia=paths(s,r+78*np.sin(a)); ib=paths(s,r-76*np.sin(a)); G,b=s.G[V],s.b[V]
        for k,y in enumerate((G[ia[:,:,None],ia[:,None,:]].sum((1,2)),G[ib[:,:,None],ib[:,None,:]].sum((1,2)),G[ia[:,:,None],ib[:,None,:]].sum((1,2)),b[ia].sum(1),b[ib].sum(1))): A[k]=A[k]+y.astype(float)
    out[i]=two(*A)[0]
m=out.max(1); o=np.argsort(-m)[:400]; sel=[]
for i in o:
    if all(abs(f[i]-f[j])>1/85. for j in sel): sel.append(i)
    if len(sel)>7: break
print('frequencies',len(f)); T00=T0
for i in sel: p=ph[out[i].argmax()]; print('P %.4f D %.1f'%(1/f[i],m[i]),'velocity crossing phase at the predicted eclipse: %.3f'%((( (2458420.-0)-(2458420.))*0+p)%1))
c=cycles(np.array([2458420.]))[0]/2; print('predicted phase at 2458420 for 3.6856 d: %.3f (or +.5)'%(c%1)); np.savez('out/perio.npz',f=f,m=m)
