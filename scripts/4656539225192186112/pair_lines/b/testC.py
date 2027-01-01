import sys; sys.path.insert(0,sys.argv[1]); from eng import *; import time
rng=np.random.default_rng(11); g_=np.load('out/gbA.npz'); E=Eng(); E.G=g_['G']; E.b=g_['b']; c=cyc(t)/2; K=np.arange(66,90.1,2)
# C: frame and sign. centre = gam - s*(vg-gam_g), gam free too
s=np.arange(.3,1.11,.05); gm=np.arange(-12,12.1,1.); M=np.array([[scan(E,S(c),-S(c),K,K,cen=(g+a-q*(vg(t)-g)-vg(t)))[0] for a in gm] for q in s]); i=np.unravel_index(M.argmax(),M.shape); print('CORALIE alone: s %.1f gamma offset %.0f D %.1f'%(s[i[0]],gm[i[1]],M.max())); print('D(s), gamma free',[(round(x,1),round(y,1)) for x,y in zip(s,M.max(1))]); j=int(np.argmin(abs(gm))); print('D(s), gamma = systemic',[(round(x,1),round(y,1)) for x,y in zip(s,M[:,j])])
np.savez('out/C.npz',s=s,gm=gm,M=M)
z=np.load('out/apo.npz') if len(sys.argv)>2 else None
if z is not None:
    U2=z['U']; mp=z['map']; ta_=2458506.537; ca=cyc(ta_)/2; KK=np.arange(66,90.1,2); J=np.zeros((len(s),len(gm)))
    A=lambda cen,k,sg: cen+sg*k*np.sin(2*np.pi*ca)
    for a,q in enumerate(s):
        for b_,o in enumerate(gm):
            cen=g+o-q*(vg(t)-g)-vg(t); ce2=g+o-q*(vg(ta_)-g)-vg(ta_); best=0
            r=scan(E,S(c),-S(c),K,K,cen=cen); ua=A(ce2,r[1],1);ub=A(ce2,r[2],-1); J[a,b_]=r[0]+mp[int(np.argmin(abs(U2-ua))),int(np.argmin(abs(U2-ub)))]
    i=np.unravel_index(J.argmax(),J.shape); print('CORALIE + APOGEE map: s %.1f gamma offset %.0f D %.1f'%(s[i[0]],gm[i[1]],J.max())); print('D(s), gamma free',[(round(x,1),round(y,1)) for x,y in zip(s,J.max(1))])
# pair centre per spectrum group, K fixed by the joint fit
print('F free period and phase, CORALIE alone'); fr=np.arange(1/8.,1/1.2,.00025); ph=np.arange(0,.5,.006); K0=np.array([78.]);K1=np.array([76.]); D=np.array([[scan(E,S((t-2458420)*f+p),-S((t-2458420)*f+p),K0,K1)[0] for p in ph] for f in fr]); m=D.max(1); o=[]; mm=m.copy()
for _ in range(8): i=mm.argmax(); o.append((round(1/fr[i],4),round(mm[i],1),round(ph[D[i].argmax()],2))); mm[abs(fr-fr[i])<.004]=0
print('trials',D.size,o,'predicted phase at 2458420: %.3f'%((cyc(2458420.)/2)%1))
# eccentric 1.8428 d orbits; eclipse at conjunction: nu+w=90 deg
def ecc(P,e_,w_,q=.636):
    n0=np.pi/2-w_; E0=2*np.arctan(np.sqrt((1-e_)/(1+e_))*np.tan(n0/2)); M0=E0-e_*np.sin(E0); cy=cyc(t)*P1/P; M=2*np.pi*cy+M0; x=M+0.
    for _ in range(100): x=M+e_*np.sin(x)
    n_=2*np.arctan2(np.sqrt(1+e_)*np.sin(x/2),np.sqrt(1-e_)*np.cos(x/2)); return np.cos(n_+w_)+e_*np.cos(w_)
KW=np.arange(40,160.1,4)
for P in ():
    R=[]
    for e_ in np.arange(0,.61,.1):
        for w_ in np.radians(np.arange(0,360,15)):
            ce=dv; f=ecc(P,e_,w_); ia=ix(ce+KW[:,None]*f); ib=ix(ce-KW[:,None]*f); Ga=E.G[ia[:,:,None],ia[:,None]].sum((1,2)).astype(float)[:,None]; Gb=E.G[ib[:,:,None],ib[:,None]].sum((1,2)).astype(float)[None]; Gab=sum(E.G[ia[:,j]][:,ib].sum(-1) for j in range(n)).astype(float); Dm,la,lb=two(Ga,Gb,Gab,E.b[ia].sum(1)[:,None],E.b[ib].sum(1)[None]); ms=1.0361e-7*(1-e_**2)**1.5*(KW[:,None]+KW[None])**3*P
            for nm,k in (('any',ms>0),('M sin3 i 1.1-1.7',(ms>1.1)&(ms<1.7))): 
                q=np.where(k,Dm,-1); i=np.unravel_index(q.argmax(),q.shape); R.append((nm,q[i],e_,np.degrees(w_),KW[i[0]],KW[i[1]],ms[i],la[i],lb[i]))
    for nm in ('any','M sin3 i 1.1-1.7'): print('P %.4f'%P,'%s: D %.1f e %.1f w %.0f K %.0f %.0f M sin3i %.2f shares %.3f %.3f'%max([r for r in R if r[0]==nm],key=lambda r:r[1]))
sys.stdout.flush()
E.bank(tpl('145417'))
def inj(T,l,shp,per2=True):
    x,y=T; Y=Y0.copy(); cc=c+shp if per2 else 2*c+shp
    for j in range(n):
        for sg in (1,-1): Y[j]+=l*np.interp(X-(dv[j]+sg*78*S(cc[j]))/C,x,y)
    return Y
sn=np.r_[rng.uniform(.06,.44,25)]
for vs in (0,9.5):
    T=tpl('134440',vs); r=[]
    for x in sn: Y=inj(T,.025,x); b=E.bnew(Y); w=H2(E,x,b=b); w1=H1(E,2*x,b=b); r.append((w[0],w[0]-w1[0],w[1],w[2],w[3],w[4]))
    r=np.array(r); print('injected HD134440 .025+.025 v sin i %g: D %.0f (%.0f-%.0f) D2-D1 %.0f (min %.0f) K %.0f+-%.1f %.0f+-%.1f shares %.4f %.4f; above 33.5: %.0f %%'%(vs,np.median(r[:,0]),*np.percentile(r[:,0],(5,95)),np.median(r[:,1]),r[:,1].min(),r[:,2].mean(),r[:,2].std(),r[:,3].mean(),r[:,3].std(),np.median(r[:,4]),np.median(r[:,5]),100*(r[:,0]>33.5).mean()),flush=True)
# K errors from the surface
print('K surface'); ks=np.arange(70,86.1,1)
for wh in (0,1):
    o=[]
    for k in ks: a=scan(E,S(c),-S(c),np.array([k]) if wh==0 else K2,np.array([k]) if wh==1 else K2); o.append((int(k),round(float(a[0]),1)))
    print('ab'[wh],o)
# width: sharp minus 9.5 for the real data and for injections of the other star (post hoc)
Tm={v:tpl('145417',v) for v in (0,9.5)}; r0=[]; bb={}
Ys={vs:[inj(tpl('134440',vs),.025,x) for x in sn[:15]] for vs in (0,9.5)}
res={0:[],9.5:[]}
for v in (0,9.5):
    E.bank(Tm[v]); r0.append(H2(E)[0])
    for vs in Ys: res[vs].append([H2(E,x,b=E.bnew(y))[0] for x,y in zip(sn,Ys[vs])])
print('width: real D(sharp)-D(9.5) %.1f'%(r0[0]-r0[1])); 
for vs in res: q=np.array(res[vs]); q=q[0]-q[1]; print(' injected at %g: median %.1f range %.1f to %.1f'%(vs,np.median(q),q.min(),q.max()))
