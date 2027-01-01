import sys; sys.path.insert(0,sys.argv[1]); from eng import *; import time
rng=np.random.default_rng(7)
E=Eng().bank(tpl('145417')); np.savez('out/gbA.npz',G=E.G,b=E.b); f0=H2(E); print('HD145417 H2',fx(f0)); print('HD145417 H1',fx(H1(E)),flush=True)
c=cyc(t)/2; p=scan(E,S(c),-S(c),np.array([78.]),np.array([78.])); print('no grid, K 78/78:',fx(p))
sh=rng.random(4000)*.5; sh=sh[(sh>.05)&(sh<.45)][:2000]; a=np.array([H2(E,x)[0] for x in sh]); a78=np.array([scan(E,S(c+x),-S(c+x),np.array([78.]),np.array([78.]))[0] for x in sh]); print('null (i) n',len(a),'median %.1f 99%% %.1f max %.1f | K fixed: 99%% %.1f max %.1f'%(np.median(a),np.percentile(a,99),a.max(),np.percentile(a78,99),a78.max()),flush=True)
P=rng.uniform(1.2,8,2000); ph=rng.random(2000); q=np.array([scan(E,S((t-2458420)/x+y),-S((t-2458420)/x+y),K2,K2)[0] for x,y in zip(P,ph)]); o=q.argsort()[::-1][:6]; print('null (ii) median %.1f 99%% %.1f max %.1f, >= real %d'%(np.median(q),np.percentile(q,99),q.max(),(q>=f0[0]).sum()),'top periods',[(round(P[i],4),round(q[i],1)) for i in o],flush=True)
print('H1 random phase 99%% %.1f'%np.percentile([H1(E,x)[0] for x in rng.random(300)],99))
print('phase profile',[(round(x,3),round(float(H2(E,x)[0]),1)) for x in np.arange(-.06,.0601,.01)])
print('per epoch, at the joint solution and at K 78/78')
for j in range(n):
    r=scan(E,S(c),-S(c),np.array([f0[1]]),np.array([f0[2]]),ep=[j]); w=H2(E,ep=[k for k in range(n) if k!=j]); print('%.3f u %.0f %.0f alone %s | without it %s'%(t[j],dv[j]+78*S(c[j]),dv[j]-78*S(c[j]),fx(r),fx(w)))
print('without both December',fx(H2(E,ep=range(6)))); print('December only',fx(H2(E,ep=[6,7])))
sys.stdout.flush()
for nm,T in (('HD134440',tpl('134440')),('HD145417 v sin i 9.5',tpl('145417',9.5)),('HD145417 v sin i 5',tpl('145417',5)),('HD145417 v sin i 20',tpl('145417',20))): E.bank(T); print(nm,'H2',fx(H2(E)),'| H1',fx(H1(E)),flush=True)
lam=np.exp(X)
for nm,k in (('4400-5150 A',lam<5150),('5150-5900 A',(lam>=5150)&(lam<5900)),('5900-6860 A',lam>=5900),('odd orders',O%2==1),('even orders',O%2==0)): e=Eng(cells=k).bank(tpl('145417')); print(nm,'H2',fx(H2(e)),'| H1',fx(H1(e)),flush=True)
D=[]
for off in np.linspace(300,1500,20):
    for sg in (1,-1): E.bank(tpl('145417'),off*sg); D.append(H2(E)[0])
print('null (iii) displaced n 40 median %.1f max %.1f'%(np.median(D),max(D)),np.round(np.sort(D)[-4:],1)); print(time.ctime())
