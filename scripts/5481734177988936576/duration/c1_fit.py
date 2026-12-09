import os
for v in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS']: os.environ[v]='1'
import json,sys,numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
fn,tag,outdir=sys.argv[1:4]; fam=sys.argv[4] if len(sys.argv)>4 else 'freeA'
d=json.load(open(fn)); S=d['real']['sectors']
rows=[]
for s in S:
    f=s['sec'][fam]
    if f.get('edge'): continue
    e=0.5*(f['T14_hi']-f['T14_lo']); e=max(e,1e-3)
    rows.append((s['sector'],s['year'],f['T14'],e,f['A'],f['A_err'],f['b'],s['exptime'],s.get('crowd') or np.nan,s['tc_off_min'],s['tc_off_err_min'],s['prov']))
R=np.array([r[:11] for r in rows],float); prov=[r[11] for r in rows]
sec,yr,T,eT,A,eA,b,ex,cr,tc,etc=R.T
def lin(x,y,e):
    w=1/e**2; X=np.vstack([np.ones_like(x),x-2022]).T
    C=np.linalg.inv(X.T@(X*w[:,None])); p=C@(X.T@(w*y)); r=(y-X@p)/e
    return p,np.sqrt(np.diag(C)),(r**2).sum(),len(y)-2,r
out=[]
def rep(lbl,m,y=T,e=eT):
    if m.sum()<3: out.append(f'{lbl}: n={m.sum()} too few'); return None
    p,pe,c2,dof,r=lin(yr[m],y[m],e[m]); s=f'{lbl}: n={m.sum()} slope {p[1]:+.3f} +- {pe[1]:.3f} /yr (z {p[1]/pe[1]:+.2f}) chi2/dof {c2/max(dof,1):.2f}; slope*sqrt(chi2/dof)-scaled err {pe[1]*np.sqrt(max(c2/max(dof,1),1)):.3f} z_s {p[1]/pe[1]/np.sqrt(max(c2/max(dof,1),1)):+.2f}'
    out.append(s); return p,pe,c2,dof,r
allm=np.ones(len(T),bool)
out.append(f'== {tag} family sec.{fam}; T14 units min; n sectors {len(T)}')
p,pe,c2,dof,r=rep('ALL',allm)
# chi2 contributions
o=np.argsort(-r**2); out.append('largest chi2 contributions (sector, resid sigma): '+', '.join(f'{int(sec[i])}:{r[i]:+.1f}' for i in o[:6]))
out.append(f'share of chi2 from top 3 sectors: {(r[o[:3]]**2).sum()/c2:.2f}; chi2/dof without top3: {(c2-(r[o[:3]]**2).sum())/(dof-3):.2f}')
for pv in sorted(set(zip(prov,ex))):
    m=np.array([(pp,ee)==pv for pp,ee in zip(prov,ex)]); rep(f'product {pv[0]} {int(pv[1])}s',m)
m120=ex<=200; rep('exptime<=200s (2-min + 200s FFI)',m120); rep('SPOC 120s only',ex==120)
yrs=np.floor(yr).astype(int)
# observing years grouped by TESS cycles: use calendar
for Y in sorted(set(yrs)):
    rep(f'leave out year {Y}',yrs!=Y)
# leave-one-out min/max z
zs=[]
for i in range(len(T)):
    m=allm.copy(); m[i]=False; pp,ppe,_,_,_=lin(yr[m],T[m],eT[m]); zs.append((pp[1]/ppe[1],int(sec[i])))
out.append(f'leave-one-out z range: {min(zs)[0]:+.2f} (drop S{min(zs)[1]}) .. {max(zs)[0]:+.2f} (drop S{max(zs)[1]})')
# leave out top3 chi2 sectors
m=allm.copy(); m[o[:3]]=False; rep('leave out top-3 chi2 sectors',m)
# step vs linear (BIC) ; candidate splits between consecutive sectors where yr gap>0.3
best=None
for i in range(1,len(T)):
    if yr[i]-yr[i-1]<0.3: continue
    w=1/eT**2; m1=np.arange(len(T))<i
    mu1=(w[m1]*T[m1]).sum()/w[m1].sum(); mu2=(w[~m1]*T[~m1]).sum()/w[~m1].sum()
    c=((T-np.where(m1,mu1,mu2))/eT)**2
    if best is None or c.sum()<best[0]: best=(c.sum(),i,mu1,mu2)
n=len(T); bic_lin=c2+2*np.log(n); bic_step=best[0]+3*np.log(n)
out.append(f'step model best split before S{int(sec[best[1]])} ({yr[best[1]]:.2f}): levels {best[2]:.1f} -> {best[3]:.1f}; chi2 {best[0]:.1f} vs linear {c2:.1f}; BIC step {bic_step:.1f} lin {bic_lin:.1f} dBIC(step-lin) {bic_step-bic_lin:+.1f}')
# within-year (per contiguous group) slopes
grp=np.cumsum(np.r_[0,np.diff(yr)>0.4])
for g in sorted(set(grp)):
    m=grp==g
    if m.sum()>=3: rep(f'within group {g} ({yr[m].min():.2f}-{yr[m].max():.2f})',m)
    w=1/eT[m]**2; out.append(f'   group {g} weighted mean T14 {(w*T[m]).sum()/w.sum():.1f} +- {1/np.sqrt(w.sum()):.1f}, mean b {b[m].mean():.3f}, mean A {A[m].mean():.3f}, mean crowd {np.nanmean(cr[m]):.4f}')
# depth trend
rep('depth A (template-scaled) vs time',allm,A,eA)
cc=np.corrcoef(T,A)[0,1]; out.append(f'corr(T14,A) {cc:+.2f}; corr(T14,crowd) {np.corrcoef(T[~np.isnan(cr)],cr[~np.isnan(cr)])[0,1]:+.2f}; corr(T14,b) {np.corrcoef(T,b)[0,1]:+.2f}')
# T14 residual vs tc offset
out.append(f'corr(T14 resid, |tc_off|) {np.corrcoef(r,np.abs(tc))[0,1]:+.2f}; corr(T14 resid, tc_off) {np.corrcoef(r,tc)[0,1]:+.2f}')
# timing: chi2 of tc_off about constant and linear
w=1/etc**2; mu=(w*tc).sum()/w.sum(); ctc=(((tc-mu)/etc)**2).sum()
pt,pte,c2t,doft,_=lin(yr,tc,etc)
out.append(f'tc_off: chi2/dof about const {ctc/(len(tc)-1):.1f}; about linear {c2t/doft:.1f} (slope {pt[1]:+.2f}+-{pte[1]:.2f} min/yr); rms {tc.std():.1f} min; median err {np.median(etc):.1f}')
print('\n'.join(out))
open(f'{outdir}/{tag}_c1_{fam}.txt','w').write('\n'.join(out)+'\n')
fig,ax=plt.subplots(3,1,figsize=(9,9),sharex=True)
cols={'1800':'tab:orange','600':'tab:purple','200':'tab:green','120':'tab:blue','20':'tab:red'}
for i in range(len(T)):
    c=cols.get(str(int(ex[i])),'k')
    ax[0].errorbar(yr[i],T[i],eT[i],fmt='o',color=c,ms=4); ax[1].errorbar(yr[i],A[i],eA[i],fmt='o',color=c,ms=4); ax[2].errorbar(yr[i],tc[i],etc[i],fmt='o',color=c,ms=4)
    ax[0].annotate(str(int(sec[i])),(yr[i],T[i]),fontsize=6,xytext=(2,2),textcoords='offset points')
xx=np.linspace(yr.min(),yr.max(),10); ax[0].plot(xx,p[0]+p[1]*(xx-2022),'k--',lw=1)
ax[0].set_ylabel('duration T14 [min]'); ax[1].set_ylabel('depth scale A'); ax[2].set_ylabel('mid-time offset [min]')
for k,c in cols.items():
    if (ex.astype(int)==int(k)).any(): ax[0].plot([],[],'o',color=c,label=k+' s')
ax[0].legend(fontsize=7,ncol=5,title='cadence',title_fontsize=7); ax[0].set_title(f'TIC {d["spec"]["tic"]}: per-sector transit fits (numbers: TESS sector)',fontsize=9)
ax[2].set_xlabel('year'); fig.tight_layout(); fig.savefig(f'{outdir}/{tag}_c1_{fam}.png',dpi=110)
