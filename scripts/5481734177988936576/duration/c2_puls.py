import os
for v in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS']: os.environ[v]='1'
import sys,glob,json,numpy as np
from astropy.timeseries import LombScargle
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
lcdir,runjson,tag,outdir=sys.argv[1:5]
d=json.load(open(runjson)); P=d['real']['P']; T0=d['real']['T0']; Dd=d['spec']['Dh']/24.
tic=d['spec']['tic']; out=[f'== {tag} TIC {tic} P {P} T0 {T0} dur {Dd*24:.2f} h depth {d["spec"]["depth_ppm"]:.0f} ppm']
out.append('sector prov texp crowd flfr procver npts | top-5 peaks (c/d : amp ppm) | rms_oot ppm | amp sum >3 c/d ppm | amp sum 0.3-3 c/d ppm')
fig,ax=plt.subplots(1,1,figsize=(9,4)); allpk=[]
for f in sorted(glob.glob(f'{lcdir}/{tic}_s*.npz')):
    z=np.load(f,allow_pickle=False); m=json.loads(str(z['meta'])); t=z['t']; y=z['pdc']
    ok=np.isfinite(t)&np.isfinite(y); t=t[ok]; y=y[ok]/np.nanmedian(y[ok])-1
    ph=((t-T0)/P+0.5)%1-0.5; oot=np.abs(ph*P)>0.75*Dd
    t2=t[oot]; y2=y[oot]
    if len(t2)<200: continue
    nyq=0.5/np.median(np.diff(t2)); fmax=min(nyq*0.95,50.)
    fr=np.linspace(0.05,fmax,int(fmax*(t2.max()-t2.min())*5))
    pw=LombScargle(t2,y2,normalization='psd').power(fr)
    amp=np.sqrt(4*pw/len(t2))*1e6
    # peaks
    idx=[]; a=amp.copy()
    for _ in range(5):
        i=int(np.argmax(a)); idx.append(i); w=int(5*len(fr)/(fmax*(t2.max()-t2.min())*5)*1)+3; a[max(0,i-w):i+w]=0
    hi=amp[fr>3]; lo=amp[(fr>0.3)&(fr<3)]
    pk=' '.join(f'{fr[i]:.3f}:{amp[i]:.0f}' for i in idx)
    out.append(f"{m['sector']} {m['prov']} {int(m.get('exptime',0))} {m.get('crowd')} {m.get('flfr')} {m.get('procver')} {len(t2)} | {pk} | {np.std(y2)*1e6:.0f} | {hi.max() if len(hi) else float('nan'):.0f} | {lo.max():.0f}")
    allpk.append((m['sector'],fr[idx[0]],amp[idx[0]]))
    if m.get('exptime')==120 and m['sector'] in (28,61,95,7,107,34,88): ax.plot(fr,amp,lw=0.6,label=f"S{m['sector']}")
ax.set_xlabel('frequency [c/d]'); ax.set_ylabel('amplitude [ppm]'); ax.legend(fontsize=7); ax.set_title(f'{tag} TIC {tic} out-of-transit PDC amplitude spectrum',fontsize=9)
fig.tight_layout(); fig.savefig(f'{outdir}/{tag}_c2_pulsation.png',dpi=110)
print('\n'.join(out)); open(f'{outdir}/{tag}_c2_pulsation.txt','w').write('\n'.join(out)+'\n')
