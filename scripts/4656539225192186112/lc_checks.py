"""lc_checks.py <tic> [...]: per-sector eclipse checks on SPOC 2-min/20-s light curves (../data/lc/<tic>_sNNN.npz; lane npz symlinked).
Per sector and flux (PDC, SAP): mid-time offset (box scan), primary depth (central half of the eclipse), odd/even depths,
secondary depth at phase 0.5 and the deepest box at phases 0.3-0.7, flux-weighted centroid shift in eclipse (c1,c2; pixels).
Per-sector window width: lane T14 interpolated in time (durations_per_sector.csv, PDC), else TOI duration.
Writes ../out/lcchk_<tic>.csv and ../out/plot_lcchk_<tic>.png (folded primary per sector coloured by year; depths vs year)."""
import sys,os,glob,json; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
H=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
LANE='work/tdur'  # the earlier search lane's folder: work/plan_comp.csv (ephemerides) and out/durations_per_sector.csv
plan=pd.read_csv(LANE+'/work/plan_comp.csv'); dps=pd.read_csv(LANE+'/out/durations_per_sector.csv')
def yr(t): return 2014.0+(t+2457000-2456658.5)/365.25
def box(t,f,tc,P,half):
    ph=((t-tc)/P+0.5)%1-0.5; m=np.abs(ph*P)<half; return m
for tic in map(int,sys.argv[1:]):
    p=plan[plan.tic==tic].iloc[0]; P=float(p.P); T0=float(p.T0)-2457000 if p.T0>2400000 else float(p.T0); Dd=float(p.Dh)/24
    d=dps[(dps.tic==tic)&(dps.flux=='pdc')&(~dps.edge_b.astype(bool))].sort_values('year')
    rows=[]; fold={}
    for fn in sorted(glob.glob(f'{H}/data/lc/{tic}_s*.npz')):
        z=np.load(fn); meta=json.loads(str(z['meta'])); sec=meta['sector']; t=z['t']
        for fl in ('pdc','sap'):
            f=z[fl].astype(float); c1=z['c1'].astype(float); c2=z['c2'].astype(float)
            g=np.isfinite(t)&np.isfinite(f)&np.isfinite(c1)&np.isfinite(c2); tt=t[g]; ff=f[g]/np.nanmedian(f[g]); x1=c1[g]; x2=c2[g]
            y=yr(np.median(tt))
            T14=np.interp(y,d.year,d.T14)/1440 if len(d)>=2 else Dd
            T14=max(T14,0.3*Dd)
            # local detrend: per epoch linear fit to points 0.75..2.0 T14 from mid
            n=np.round((tt-T0)/P); tc_lin=T0+n*P
            best=(0,0)
            out_f=np.full_like(ff,np.nan)
            def detrend(off):
                o=np.full_like(ff,np.nan)
                for k in np.unique(n):
                    for shift in (0.0,0.5):
                        mid=T0+(k+shift)*P+off; w=np.abs(tt-mid)<max(2.0*T14,T14+0.12)
                        oot=w&(np.abs(tt-mid)>0.75*T14)
                        if oot.sum()<10 or (w&~oot).sum()<3: continue
                        cf=np.polyfit(tt[oot]-mid,ff[oot],1); o[w]=ff[w]/np.polyval(cf,tt[w]-mid)
                return o
            # offset scan on the raw-normalised data (+-min(0.1P, 3h))
            offs=np.arange(-min(0.1*P,0.125),min(0.1*P,0.125)+1e-9,2/1440)
            ph=lambda off: (((tt-T0-off)/P+0.5)%1)-0.5
            sc=[]
            for off in offs:
                m=np.abs(ph(off)*P)<0.25*T14; mo=(np.abs(ph(off)*P)>0.75*T14)&(np.abs(ph(off)*P)<2*T14)
                sc.append(np.nanmedian(ff[mo])-np.nanmean(ff[m]) if m.sum()>3 and mo.sum()>10 else -1)
            off=offs[int(np.argmax(sc))]
            o=detrend(off); phs=ph(off)
            cen=np.abs(phs*P)<0.25*T14; near=(np.abs(phs*P)>0.75*T14)&(np.abs(phs*P)<2*T14)
            ep=np.round((tt-T0-off)/P).astype(int)
            def dep(m):
                v=1-o[m]; v=v[np.isfinite(v)]
                if len(v)<3: return np.nan,np.nan,len(v)
                return float(np.mean(v)),float(np.std(v)/np.sqrt(len(v))),len(v)
            r=dict(tic=tic,sector=sec,flux=fl,year=round(y,3),T14_used_min=round(T14*1440,1),off_min=round(off*1440,1),crowd=meta.get('crowd'))
            r['dep'],r['dep_e'],r['n_in']=dep(cen)
            r['dep_odd'],r['dep_odd_e'],_=dep(cen&(ep%2==1)); r['dep_even'],r['dep_even_e'],_=dep(cen&(ep%2==0))
            sec2=np.abs(((phs+0.5)%1-0.5)*P)<0.25*T14  # phase 0.5
            sec2=np.abs((phs%1-0.5)*P)<0.25*T14
            r['dep_sec05'],r['dep_sec05_e'],_=dep(sec2)
            # scan 0.3..0.7 using a global running-median detrend (window 3 T14) for the secondary search
            # (use local-detrended points where available, else skip)
            best=(np.nan,np.nan,np.nan)
            for phc in np.arange(0.30,0.701,0.005):
                m=np.abs((phs%1-phc)*P)<0.25*T14
                v=1-ff[m]; vo=ff[(np.abs((phs%1-phc)*P)>0.75*T14)&(np.abs((phs%1-phc)*P)<2*T14)]
                if m.sum()>10 and len(vo)>10:
                    dd=np.median(vo)-np.mean(ff[m]); e=np.std(ff[m])/np.sqrt(m.sum())
                    if not np.isfinite(best[0]) or dd/e>best[0]/best[1]: best=(dd,e,phc)
            r['sec_scan_dep'],r['sec_scan_e'],r['sec_scan_phase']=best
            # centroid shift in eclipse (pixels): mean in central half minus nearby out-of-eclipse
            for nm,xx in (('dc1',x1),('dc2',x2)):
                if cen.sum()>3 and near.sum()>10:
                    r[nm]=float(np.mean(xx[cen])-np.mean(xx[near])); r[nm+'_e']=float(np.std(xx[near])*np.sqrt(1/cen.sum()+1/near.sum()))
            rows.append(r)
            if fl=='pdc': fold[sec]=(y,phs*P*24,o,T14)
    R=pd.DataFrame(rows); R.to_csv(f'{H}/out/lcchk_{tic}.csv',index=False)
    # plot
    fig,ax=plt.subplots(1,3,figsize=(16,4.5))
    ys=np.array([v[0] for v in fold.values()]); cm=plt.cm.viridis
    for s,(y,x,o,T14) in sorted(fold.items()):
        m=np.isfinite(o)&(np.abs(x)<2.2*T14*24)
        if m.sum()<20: continue
        b=np.linspace(-2.2*T14*24,2.2*T14*24,60); i=np.digitize(x[m],b)
        mb=[np.nanmean(o[m][i==k]) if (i==k).sum()>2 else np.nan for k in range(1,len(b))]
        ax[0].plot(0.5*(b[1:]+b[:-1]),mb,'-',color=cm((y-ys.min())/max(1e-3,np.ptp(ys))),lw=1)
    ax[0].set_xlabel('hours from mid-eclipse (per-sector offset)'); ax[0].set_ylabel('PDC flux (local linear detrend)'); ax[0].set_title('primary, binned; colour = year (dark early)')
    for fl,mk in (('pdc','o'),('sap','s')):
        q=R[R.flux==fl]
        ax[1].errorbar(q.year,q.dep*1e3,q.dep_e*1e3,fmt=mk,ms=4,label=f'{fl} primary')
        ax[1].errorbar(q.year,q.sec_scan_dep*1e3,q.sec_scan_e*1e3,fmt=mk,ms=3,mfc='none',label=f'{fl} deepest box ph 0.3-0.7')
    ax[1].set_ylabel('depth (ppt), central half of eclipse'); ax[1].set_xlabel('year'); ax[1].legend(fontsize=7)
    q=R[R.flux=='pdc']
    ax[2].errorbar(q.year-0.02,q.dep_odd*1e3,q.dep_odd_e*1e3,fmt='o',ms=4,label='odd'); ax[2].errorbar(q.year+0.02,q.dep_even*1e3,q.dep_even_e*1e3,fmt='s',ms=4,label='even')
    ax[2].errorbar(q.year,q.dep_sec05*1e3,q.dep_sec05_e*1e3,fmt='^',ms=4,label='phase 0.5')
    ax[2].set_xlabel('year'); ax[2].set_ylabel('depth (ppt), PDC'); ax[2].legend(fontsize=7); ax[2].axhline(0,color='k',lw=0.5)
    fig.suptitle(f'TIC {tic} {p["name"]}: per-sector eclipse checks (TESS SPOC 2-min/20-s)'); fig.tight_layout(); fig.savefig(f'{H}/out/plot_lcchk_{tic}.png',dpi=90); plt.close(fig)
    print(tic,len(R),flush=True)
