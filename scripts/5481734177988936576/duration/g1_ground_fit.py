"""Ground-based TOI-4505 transits (ExoFOP, untrusted data: parsed as numbers only). Prereg: prereg_addendum_1.txt.
Model: ../timing/dtchain.py Template/deficit/t14, k, a/R*, u1, u2, P fixed; free tc, b, depth scale A; baseline polynomial
in time (deg 2 primary) fitted linearly together with A. usage: run_json rawdir outdir"""
import os
for v in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS']: os.environ[v]='1'
import sys,json,numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
runjson,raw,outd=sys.argv[1:4]; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','timing'))
import dtchain as C
R=json.load(open(runjson))['real']; tp=R['template']; P=R['P']; T0=R['T0']
k,aR=tp['k'],tp['aR']
FILES=[('236285','ASTEP 0.4m','Rc','2021-08-11','csv'),('891289','ASTEP+ 0.4m','R-ASTEP+','2022-07-08','csv'),('890519','ASTEP+ 0.4m','R-ASTEP+','2022-08-16','csv'),
       ('211970','ASTEP 0.4m','Rc','2021-05-06','csv'),('927302','ASTEP+ 0.4m','R-ASTEP+','2023-04-26','csv'),('927297','ASTEP+ 0.4m','B-ASTEP+','2023-04-26','csv'),
       ('927398','ASTEP+ 0.4m','R-ASTEP+','2023-06-24','csv'),('927391','ASTEP+ 0.4m','B-ASTEP+','2023-06-24','csv'),
       ('935233','MoanaES 0.6m','r','2022-02-02','dat'),('935329','MoanaES 0.6m','r','2022-03-13','dat'),('935425','MoanaES 0.6m','r','2022-04-21','dat'),
       ('935680','MoanaES 0.6m','i','2022-11-21','dat'),('935767','MoanaES 0.6m','r','2022-12-30','dat'),('936610','MoanaES 0.6m','r','2023-03-18','dat')]
def load(fid,kind):
    rows=[]
    for line in open(f'{raw}/f_{fid}.bin',errors='replace'):
        s=line.strip().replace(',',' ').split()
        if not s or s[0].startswith('#') or s[0].upper().startswith('BJD'): continue
        try: v=[float(x) for x in s]
        except ValueError: continue
        rows.append(v)
    a=np.array(rows)
    if kind=='csv': t=a[:,0]+(2460000 if np.median(a[:,0])<1000 else 2450000)-2457000; f=a[:,1]; e=a[:,2]; am=a[:,3]
    else: t=a[:,0]-2457000; f=10**(-0.4*(a[:,1]-np.median(a[:,1]))); e=a[:,2]*0.921*f; am=None
    o=np.argsort(t); g=np.isfinite(f)&np.isfinite(e)&(e>0)
    o=o[g[o]]
    return t[o],f[o],e[o],(am[o] if am is not None else None)
def year(t): return 2000+(t+2457000-2451544.5)/365.25
def fitgrid(t,f,e,deg,u1,u2,tc0,am=None,bgrid=None,tcgrid=None):
    tpl=C.Template(k,u1,u2); texp=np.full(len(t),max(np.median(np.diff(t))*86400,1.0))
    tm=t-t.mean(); best=None; prof={}
    for b in bgrid:
        cb=None
        for tc in tcgrid:
            n=np.round((tc-T0)/P); dt=t-(T0+n*P)-(tc-(T0+n*P))
            dfc=C.deficit(dt,texp,P,aR,b,tpl)
            if dfc.max()<=0: continue
            X=[tm**j for j in range(deg+1)]
            if am is not None: X.append(am-am.mean())
            X=np.array(X+[-dfc]).T; w=1/e
            c,*_=np.linalg.lstsq(X*w[:,None],f*w,rcond=None); r=(f-X@c)/e; c2=(r**2).sum()
            if c[-1]<=0: continue
            if cb is None or c2<cb[0]: cb=(c2,tc,c,X@c,dfc)
        if cb is None: continue
        prof[b]=cb
        if best is None or cb[0]<best[0]: best=(cb[0],b)+cb[1:]
    return best,prof
def beta(res,t,e):
    bs=[]
    for m in (10,20,30,45,60):
        nb=max(int(m/(np.median(np.diff(t))*1440)),1)
        if nb<2: continue
        nbin=len(res)//nb
        if nbin<5: continue
        rb=res[:nbin*nb].reshape(nbin,nb).mean(1); s1=res.std()
        exp=s1/np.sqrt(nb)*np.sqrt(nbin/(nbin-1)); bs.append(rb.std()/exp)
    return max(1.0,np.median(bs)) if bs else 1.0
# TESS line
S=R['sectors']; ty=np.array([s['year'] for s in S]); tT=np.array([s['sec']['freeA']['T14'] for s in S]); te=np.array([0.5*(s['sec']['freeA']['T14_hi']-s['sec']['freeA']['T14_lo']) for s in S]); ex=np.array([s['exptime'] for s in S])
def line(m):
    X=np.c_[np.ones(m.sum()),ty[m]-2022]; w=1/te[m]**2; Cv=np.linalg.inv(X.T@(X*w[:,None])); p=Cv@(X.T@(w*tT[m])); r=(tT[m]-X@p)/te[m]; s=max(1,(r**2).sum()/(m.sum()-2)); return p,Cv*s
pl,Cl=line(np.ones(len(S),bool)); p2,C2=line(ex==120)
wmean=(tT/te**2).sum()/(1/te**2).sum(); wmean_e=np.sqrt(1/(1/te**2).sum())*np.sqrt(max(1,(((tT-wmean)/te)**2).sum()/(len(tT)-1)))
def lineval(p,Cv,y): x=np.array([1,y-2022]); return x@p,np.sqrt(x@Cv@x)
out=[f'g1_ground_fit: k {k:.5f} a/R* {aR:.3f} P {P:.6f} u(primary) {tp["u1"]:.3f},{tp["u2"]:.3f}; TESS line (all sectors, chi2-scaled): T14 = {pl[0]:.1f} + {pl[1]:.2f}*(yr-2022); 120-s: {p2[0]:.1f} + {p2[1]:.2f}*(yr-2022); TESS weighted mean {wmean:.1f} +- {wmean_e:.1f}']
out.append('file date tel filter | n cad_s span_h | tc_BTJD (O-C vs lane ephem, min) | b | T14 min  -err +err (deg2) | A | chi2r beta | covers T1/T4 (pre,post OOT min, max gap in window) FULL? | T14 deg1, deg3, airmass, u+-0.1')
res=[]
bgrid=np.r_[np.linspace(0,0.40,9),np.linspace(0.405,0.95,110)]
fig,axs=plt.subplots(len(FILES),1,figsize=(8,2.0*len(FILES)))
for ax,(fid,tel,flt,date,kind) in zip(axs,FILES):
    t,f,e,am=load(fid,kind)
    if len(t)<30: out.append(f'{fid} {date} too few points'); continue
    n0=np.round((t.mean()-T0)/P); tcl=T0+n0*P
    tcg=tcl+np.arange(-180,181,4)/1440.
    b0,_=fitgrid(t,f,e,2,tp['u1'],tp['u2'],tcl,None,np.linspace(0,0.95,12),tcg)
    if b0 is None: out.append(f'{fid} {date} no fit'); continue
    tcf=b0[2]+np.arange(-12,12.1,1.0)/1440.
    best,prof=fitgrid(t,f,e,2,tp['u1'],tp['u2'],tcl,None,bgrid,tcf)
    c2,b,tc,cf,mod,dfc=best; r=(f-mod)/e; dof=len(t)-5
    # 5-sigma clip once and refit
    s=np.std(r); keep=np.abs(r-np.median(r))<5*s
    if (~keep).sum():
        t,f,e=t[keep],f[keep],e[keep]; am=am[keep] if am is not None else None
        best,prof=fitgrid(t,f,e,2,tp['u1'],tp['u2'],tcl,None,bgrid,tcf); c2,b,tc,cf,mod,dfc=best; r=(f-mod)/e; dof=len(t)-5
    chir=c2/dof; bt=beta(r*e,t,e); scale=chir*bt**2
    bs=np.array(sorted(prof)); cs=np.array([prof[x][0] for x in bs]); T=np.array([C.t14(P,aR,x,k)*1440 for x in bs])
    T14=C.t14(P,aR,b,k)*1440; dd=(cs-c2)/scale; i0=int(np.argmin(dd))
    def cross(rng):
        for i in rng:
            if dd[i]>1.0:
                j=i-1 if rng.step>0 else i+1
                return T[j]+(T[i]-T[j])*(1.0-dd[j])/(dd[i]-dd[j])
        return T[rng.stop-rng.step] if len(rng) else T[i0]
    # T decreases with b: higher b -> lower T14
    lo=cross(range(i0+1,len(bs),1)); hi=cross(range(i0-1,-1,-1))
    lo,hi=min(lo,T14),max(hi,T14)
    # coverage
    h=C.t14(P,aR,b,k)/2; t1,t4=tc-h,tc+h; pre=(t1-t.min())*1440; post=(t.max()-t4)*1440
    win=(t>t1-30/1440)&(t<t4+30/1440); gap=np.max(np.diff(t[win]))*1440 if win.sum()>2 else 999
    full=pre>=30 and post>=30 and gap<=30
    sens=[]
    for deg,useam,du in ((1,False,0),(3,False,0),(2,True,0),(2,False,0.1),(2,False,-0.1)):
        if useam and am is None: sens.append('na'); continue
        bb,_=fitgrid(t,f,e,deg,tp['u1']+du,tp['u2']+du,tcl,am if useam else None,bgrid,tcf)
        sens.append(f'{C.t14(P,aR,bb[1],k)*1440:.0f}')
    oc=(tc-tcl)*1440
    out.append(f'{fid} {date} {tel} {flt} | {len(t)} {np.median(np.diff(t))*86400:.0f} {(t.max()-t.min())*24:.1f} | {tc:.4f} ({oc:+.0f}) | {b:.3f} | {T14:.1f} -{T14-lo:.1f} +{hi-T14:.1f} | {cf[-1]:.3f} | {chir:.2f} {bt:.2f} | {pre:.0f},{post:.0f},{gap:.0f} {"FULL" if full else "partial"} | {",".join(sens)}')
    res.append(dict(fid=fid,date=date,tel=tel,flt=flt,year=year(tc),T14=T14,lo=lo,hi=hi,full=full,b=b,oc=oc,sens=sens))
    ax.errorbar((t-tc)*24,f,e,fmt='.',ms=1.5,color='0.6',elinewidth=0.3); ax.plot((t-tc)*24,mod,'r-',lw=1)
    ax.axvline(-h*24,color='b',lw=0.5); ax.axvline(h*24,color='b',lw=0.5)
    ax.set_title(f'{date} {tel} {flt}  T14 {T14:.0f} (+{hi-T14:.0f}/-{T14-lo:.0f}) min  {"FULL" if full else "partial"}',fontsize=7); ax.tick_params(labelsize=6)
fig.tight_layout(); fig.savefig(f'{outd}/F00283_g1_ground_fits.png',dpi=90)
# comparison
out.append('COMPARISON (full transits only): epoch, T14_ground, line value +- err, delta, z ; vs 120-s line')
F=[x for x in res if x['full']]; zz=[];zc=[]
for x in F:
    eg=0.5*(x['hi']-x['lo']); v,ve=lineval(pl,Cl,x['year']); v2,ve2=lineval(p2,C2,x['year'])
    z=(x['T14']-v)/np.hypot(eg,ve); z2=(x['T14']-v2)/np.hypot(eg,ve2); z0=(x['T14']-wmean)/np.hypot(eg,wmean_e); zz.append(z); zc.append(z0)
    out.append(f"  {x['date']} ({x['year']:.3f}) {x['tel']} {x['flt']}: {x['T14']:.1f} +- {eg:.1f} | line {v:.1f} +- {ve:.1f} delta {x['T14']-v:+.1f} z {z:+.2f} | 120-s line {v2:.1f} z {z2:+.2f} | const {wmean:.1f} z {z0:+.2f}")
from scipy.stats import chi2 as CH
if F:
    c_line=float(np.sum(np.square(zz))); c_const=float(np.sum(np.square(zc))); n=len(F)
    out.append(f'  joint: chi2 vs TESS line {c_line:.2f} / {n} (p {CH.sf(c_line,n):.3f}); vs constant {c_const:.2f} / {n} (p {CH.sf(c_const,n):.3f}); dchi2(const-line) {c_const-c_line:+.2f}')
    if n>=2:
        yy=np.array([x['year'] for x in F]); TT=np.array([x['T14'] for x in F]); EE=np.array([0.5*(x['hi']-x['lo']) for x in F])
        X=np.c_[np.ones(n),yy-2022]; w=1/EE**2; Cv=np.linalg.inv(X.T@(X*w[:,None])); pp=Cv@(X.T@(w*TT))
        out.append(f'  ground-only slope {pp[1]:+.1f} +- {np.sqrt(Cv[1,1]):.1f} min/yr (n={n}, span {yy.max()-yy.min():.2f} yr)')
print('\n'.join(out)); open(f'{outd}/F00283_g1_ground.txt','w').write('\n'.join(out)+'\n')
json.dump(res,open(f'{outd}/F00283_g1_ground.json','w'),indent=1,default=float)
fig,ax=plt.subplots(figsize=(8,4.5))
for c,m in (('tab:orange',ex==1800),('tab:green',ex==200),('tab:blue',ex==120)): ax.errorbar(ty[m],tT[m],te[m],fmt='o',ms=3,color=c,label=f'TESS {int(ex[m][0])} s' if m.any() else None)
xx=np.linspace(2018.4,2026,50); v=np.array([lineval(pl,Cl,q) for q in xx]); ax.plot(xx,v[:,0],'k--',lw=1,label='TESS line'); ax.fill_between(xx,v[:,0]-v[:,1],v[:,0]+v[:,1],color='k',alpha=0.15)
for x in res:
    ax.errorbar(x['year'],x['T14'],[[x['T14']-x['lo']],[x['hi']-x['T14']]],fmt='s' if x['full'] else 'x',color='tab:red' if x['full'] else 'tab:pink',ms=6,label=None)
ax.plot([],[],'s',color='tab:red',label='ASTEP, full transit'); ax.plot([],[],'x',color='tab:pink',label='ASTEP, partial (not used)')
ax.set_xlabel('year'); ax.set_ylabel('duration T14 [min]'); ax.set_ylim(380,580); ax.legend(fontsize=7); ax.set_title('TOI-4505.01: transit duration, TESS per sector and ASTEP transits from ExoFOP',fontsize=9)
fig.tight_layout(); fig.savefig(f'{outd}/F00283_g1_T14_vs_TESS.png',dpi=110)
