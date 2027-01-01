"""CORALIE S2D -> order-wise arrays on ln lambda (air, giant frame), 2.5 km/s"""
import sys,glob; sys.path.insert(0,sys.argv[1]); from kin import *; from tm import tpl; from astropy.io import fits
from scipy.ndimage import uniform_filter1d
DV=2.5; F=sorted(glob.glob('work/spec/dl/coralie/coralie/*/*/*S2D_A.fits')); raw=[];v=[];t=[];berv=[]
x,y=tpl('145417')
for f in F:
    h=fits.open(f); H=h[0].header; t.append(H['ESO QC BJD']); berv.append(H['ESO QC BERV']); D=[np.asarray(h[k].data) for k in (1,2,3,5)]; raw.append(D); vs=np.arange(-60,260,1.); num=0*vs
    for o in range(20,69):
        w=D[3][o].astype(float); k=(w>4400)&(w<6860)&(D[1][o]>0)&(D[2][o]==0)
        if k.sum()<800: continue
        l=np.log(w[k]); fl=D[0][o][k].astype(float); s=fl/uniform_filter1d(fl,151)-1; s=np.clip(s,-1,.5)
        T=np.array([np.interp(l-a/C,x,y) for a in vs]); T=T-uniform_filter1d(T,151,axis=1); num+=T@s
    i=num.argmax(); p=np.polyfit(vs[i-3:i+4],num[i-3:i+4],2); v0=-p[1]/2/p[0]; v.append(v0); far=abs(vs-v0)>40; print(f[-37:-14],'BJD %.4f v %.2f orbit %.2f peak/rms %.0f berv %.2f'%(t[-1],v0,vg(t[-1]),num.max()/num[far].std(),berv[-1]),flush=True)
v=np.array(v); t=np.array(t); print('rms to orbit',(v-vg(t)).std(),'offset',(v-vg(t)).mean()); V=vg(t)+(v-vg(t)).mean()*0      # orbit velocities, offset 0
Y=[];W=[];XX=[];OR=[]
for o in range(20,69):
    w0=raw[0][3][o]
    if np.median(w0)<4420 or np.median(w0)>6850: continue
    lo=max(np.log(r[3][o].min())-a/C for r,a in zip(raw,V)); hi=min(np.log(r[3][o].max())-a/C for r,a in zip(raw,V)); X=np.arange(lo+20*DV/C,hi-20*DV/C,DV/C); ys=[];ws=[]
    for D,a,b in zip(raw,V,berv):
        w=D[3][o].astype(float); s=D[1][o].astype(float); fl=D[0][o].astype(float); k=(D[2][o]==0)&(s>0)&np.isfinite(fl); l=np.log(w)-a/C
        fr=(l-X[0])/(DV/C)+.5; i=np.floor(fr).astype(int); k&=(i>=0)&(i<len(X)); iv=1/np.where(s>0,s,1)**2; A=np.bincount(i[k],(fl*iv)[k],len(X)); Bn=np.bincount(i[k],iv[k],len(X)); y=np.where(Bn>0,A/np.maximum(Bn,1e-30),np.nan)
        # native pixel is about as wide as the cell: fill empty cells by interpolation, weight 0
        g0=np.isfinite(y); y=np.interp(X,X[g0],y[g0]); c=np.polynomial.Chebyshev.fit(X,y,6); 
        for it in range(5): rr=y/c(X)-1; q=1.4826*np.median(abs(rr-np.median(rr))); u=(rr>-.7*q)&(rr<4*q); c=np.polynomial.Chebyshev.fit(X[u],y[u],6)
        cc=c(X); lam=np.exp(X+(a-b)/C); m=g0&(cc>.1*np.median(cc))
        for p,q in ((5885,5901),(6276,6320),(6555,6572),(6864,6960)): m&=~((lam>p)&(lam<q))
        ys.append(y/cc-1); ws.append(np.where(m,Bn*cc**2,0))
    Y.append(np.array(ys));W.append(np.array(ws));XX.append(X);OR.append(np.full(len(X),o))
Y=np.concatenate(Y,1);W=np.concatenate(W,1);X=np.concatenate(XX);O=np.concatenate(OR); print('orders',len(XX),'cells',Y.shape,'S/N per cell',[round(float(np.sqrt(np.median(a[a>0]))),1) for a in W])
np.savez('out/cor.npz',Y=Y,W=W,X=X,O=O,t=t,V=V,v=v,berv=berv)
