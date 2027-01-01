import sys; sys.path.insert(0,sys.argv[1]); from eng import *
E=Eng(); g_=np.load('out/gbA.npz'); E.G=g_['G'];E.b=g_['b']
for P0 in (3.6866,3.4874,3.7879,1.2274,1.7283,1.5*1.2274):
    f=1/P0+np.arange(-.002,.00201,.0001); ph=np.arange(0,.5,.01); b=(-1,)
    for x in f:
        for p in ph:
            r=scan(E,S((t-2458420)*x+p),-S((t-2458420)*x+p),K2,K2)
            if r[0]>b[0]: b=(r[0],1/x,p,r[1],r[2],r[3],r[4])
    print('local maximum near %.4f: D %.1f P %.4f phase %.2f K %.0f %.0f shares %.3f %.3f'%((P0,)+b),flush=True)
for nm in ('145417','134440'): print('v sin i profile',nm,[(v,round(float(H2(E.bank(tpl(nm,v)))[0]),1)) for v in (0,2,3,4,6,8,9.5,11)],flush=True)
E.bank(tpl('145417'))
lam=np.exp(X); W=W0.copy()
for j in range(n):
    for l0 in (4861.3,4958.9,5006.8,6300.3,6548.0,6562.8,6583.5,6716.4,6730.8):
        o=lam*np.exp(V_[j]/C) if False else lam*np.exp(z['V'][j]/C); W[j][abs(o-l0*(1+270/C))<1.2]=0; W[j][abs(o-l0)<.8]=0
W0[:]=W; e=Eng().bank(tpl('145417')); print('nebular and sky lines masked: H2',fx(H2(e)),'H1',fx(H1(e)))
