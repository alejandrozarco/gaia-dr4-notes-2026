"""C2a follow-up: pre-whiten gamma-Dor-like modes per sector (sinusoids fitted out of transit, subtracted everywhere), write npz copies
under <work>/lc_pw, then rerun the transit chain (transit_chain.chain) in fixed-template mode on (a) original and
(b) pre-whitened light curves; per-sector T14 tables + linear slopes. usage: lcdir runjson tag work nfreq"""
import os
for v in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS']: os.environ[v]='1'
import sys,glob,json,numpy as np
from astropy.timeseries import LombScargle
lcdir,runjson,tag,work,nf=sys.argv[1:6]; nf=int(nf)
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import transit_chain as RT
d=json.load(open(runjson)); R=d['real']; P=R['P']; T0=R['T0']; Dd=d['spec']['Dh']/24.; tic=d['spec']['tic']
os.makedirs(f'{work}/lc_pw',exist_ok=True)
log=[]
def prewhiten(t,y,mask):
    tt=t[mask]; yy=y[mask]-np.mean(y[mask]); freqs=[]
    nyq=0.5/np.median(np.diff(tt)); fmax=min(0.95*nyq,25.)
    fr=np.linspace(0.2,fmax,int((fmax-0.2)*(tt.max()-tt.min())*10))
    res=yy.copy()
    for k in range(nf):
        ls=LombScargle(tt,res,fit_mean=True); pw=ls.power(fr,normalization='psd'); i=int(np.argmax(pw))
        # local refine
        f0=fr[i]; fl=np.linspace(f0-0.02,f0+0.02,401); f0=fl[int(np.argmax(LombScargle(tt,res).power(fl)))]
        amp=np.sqrt(4*pw[i]/len(tt)); noise=np.median(np.sqrt(4*pw/len(tt)))
        if amp<4*noise: break
        freqs.append(f0)
        X=np.column_stack([np.ones_like(tt)]+[g(2*np.pi*f*tt) for f in freqs for g in (np.sin,np.cos)])
        c,*_=np.linalg.lstsq(X,yy,rcond=None); res=yy-X@c
    if not freqs: return y, [], 0.0
    Xa=np.column_stack([np.ones_like(t)]+[g(2*np.pi*f*t) for f in freqs for g in (np.sin,np.cos)])
    model=Xa@c
    return y-(model-c[0]), freqs, float(np.std(res))
lcs_o=[];lcs_p=[]
for f in sorted(glob.glob(f'{lcdir}/{tic}_s*.npz')):
    z=np.load(f,allow_pickle=False); m=json.loads(str(z['meta'])); t=z['t']
    dt=((t-T0)/P+0.5)%1-0.5; mask=np.abs(dt*P)>0.5*Dd+0.06
    out={}
    for col in ('pdc','sap'):
        y=z[col]; yp,fq,rr=prewhiten(t,y,mask); out[col]=yp
        if col=='pdc': log.append(dict(sector=m['sector'],nfreq=len(fq),freqs=[round(x,4) for x in fq],rms_resid_ppm=round(rr*1e6,1),rms_before_ppm=round(float(np.std(y[mask]))*1e6,1)))
    np.savez_compressed(f'{work}/lc_pw/'+os.path.basename(f),t=t,pdc=out['pdc'],sap=out['sap'],meta=str(z['meta']))
    base=dict(sector=m['sector'],prov=m['prov'],t=t,exptime=m['exptime'],crowd=m.get('crowd',np.nan),texp_check=m.get('texp_check'),cadence_s=m.get('cadence_s'))
    lcs_o.append(dict(base,pdc=z['pdc'],sap=z['sap'])); lcs_p.append(dict(base,pdc=out['pdc'],sap=out['sap']))
json.dump(log,open(f'{work}/{tag}_prewhiten_log.json','w'),indent=0)
sp=d['spec']; fixed=R['template']
res={}
for lab,L in (('orig_fixedtpl',lcs_o),('prewhitened_fixedtpl',lcs_p),('prewhitened_freetpl',lcs_p)):
    fx=None if lab.endswith('freetpl') else fixed
    T=RT.chain(L,P,T0,sp.get('sigP',np.nan),Dd,sp['depth_ppm'],sp.get('b0',np.nan),sp.get('teff',np.nan),[tuple(o) for o in sp.get('others',[])],ttv=False,fixed=fx)
    res[lab]=T; print(lab,T.get('status'),flush=True)
s=json.dumps(res,default=lambda o: o.item() if hasattr(o,'item') else (o.tolist() if hasattr(o,'tolist') else str(o)))
open(f'{work}/{tag}_refit.json','w').write(s)
