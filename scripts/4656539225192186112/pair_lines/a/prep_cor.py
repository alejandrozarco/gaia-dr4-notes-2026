"""prep_cor.py: CORALIE orders -> merged spectra on a log grid (2 km/s) in the giant's frame. Air wavelengths."""
import sys,glob,numpy as np; sys.path.insert(0,sys.argv[1]); from tmpl import *; from astropy.io import fits
from scipy.ndimage import uniform_filter1d
DV=2.; X=np.arange(np.log(4700.),np.log(6860.),DV/CC); n=len(X); lam=np.exp(X)
x,y=logspec(5000,4650,6900,1.,fwhm=4.,g='3.0'); YY=[];WW=[];V=[];T=[]
def rebin(xe,f,iv,x0,nx):      # error-weighted mean of native pixels in each grid cell
    i=np.floor((xe-x0)/(DV/CC)+.5).astype(int); k=(i>=0)&(i<nx)&(iv>0); return np.bincount(i[k],(f*iv)[k],nx),np.bincount(i[k],iv[k],nx)
for f in sorted(glob.glob('dl/coralie/coralie/*/*/*S2D_A.fits')):
    h=fits.open(f); H=h[0].header; F=h[1].data; S=h[2].data; W=h[5].data; Q=h[3].data; berv=H['ESO QC BERV']; sp=[]
    for o in range(38,69):
        w=np.asarray(W[o],float); k=(Q[o]==0)&(S[o]>0)&np.isfinite(F[o])&(w>4690)&(w<6880)
        if k.sum()<500: continue
        l=np.log(w[k]); fl=np.asarray(F[o][k],float); s=np.asarray(S[o][k],float); u0=(l-l.mean())/(l.max()-l.min())*2; p=np.polyfit(u0,fl,5,w=1/s)
        for it in range(6):
            r=(fl-np.polyval(p,u0))/s; u=(r>-.8)&(r<4); p=np.polyfit(u0[u],fl[u],5,w=1/s[u])
        c=np.polyval(p,u0); g=c>.15*np.median(c); sp.append((l[g],(fl/c-1)[g],((c/s)**2)[g]))
    # giant velocity
    vg=np.arange(120.,180.,.5); num=[];den=[]
    for v in vg:
        a=b=0
        for l,q,iv in sp:
            t=np.interp(l-v/CC,x,y); iv=iv*(np.abs(q)*np.sqrt(iv)<1e9); t=t-(t*iv).sum()/iv.sum(); a+=(iv*t*q).sum(); b+=(iv*t*t).sum()
        num.append(a);den.append(b)
    z=np.array(num)/np.sqrt(den); i=int(np.argmax(z)); p=np.polyfit(vg[i-6:i+7],z[i-6:i+7],2); v0=-p[1]/2/p[0]
    A=np.zeros(n);B=np.zeros(n)
    for l,q,iv in sp:
        a,b=rebin(l-v0/CC,q,iv,X[0],n); A+=a;B+=b
    y0=np.where(B>0,A/np.maximum(B,1e-9),0); obs=lam*np.exp((v0-berv)/CC)       # observer wavelengths for the telluric mask
    for a,b in ((5880,5985),(6270,6335),(6450,6600),(6835,6900)): B[(obs>a)&(obs<b)]=0
    YY.append(y0);WW.append(B);V.append(v0);T.append(H['ESO QC BJD']); print(f[-37:-14],'v %.2f z %.0f median S/N per 2 km/s %.1f berv %.2f'%(v0,z[i],np.sqrt(np.median(B[B>0])),berv),flush=True)
Y=np.array(YY);W=np.array(WW)
# spikes: against the mean of the other epochs
for it in range(3):
    m=(W*Y).sum(0)/np.maximum(W.sum(0),1e-9); r=(Y-m)*np.sqrt(W); sc=1.4826*np.array([np.median(np.abs(r[j][W[j]>0])) for j in range(len(Y))]); bad=np.abs(r)>5*sc[:,None]; W[bad]=0; print('scale',np.round(sc,2),'clipped',int(bad.sum()))
np.savez('out/cor.npz',Y=Y.astype('f4'),W=W.astype('f4'),v=V,t=T,x=X)
