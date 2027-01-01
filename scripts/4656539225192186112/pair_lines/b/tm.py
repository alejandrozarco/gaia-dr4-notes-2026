"""real-star templates: HARPS ADP -> r-1 on ln lambda (air), rest frame; broadening"""
import sys; sys.path.insert(0,"work/skept_spec/code")
import numpy as np; from astropy.io import fits; from scipy.ndimage import percentile_filter,gaussian_filter1d
C=299792.458; B='work/'
FI={'145417':B+'skept_spec/dl/eso/ADP.2014-09-23T11_05_52.377.fits','134440':B+'skept_spec/dl/eso/ADP.2014-09-17T11_22_34.000.fits'}
DX=1.0/C
def rot(vs,eps=.6):
    n=int(np.ceil(vs)); u=np.arange(-n,n+1)/vs; k=np.where(abs(u)<1,2*(1-eps)*np.sqrt(np.maximum(1-u*u,0))+np.pi*eps/2*(1-u*u),0); return k/k.sum()
def bosz():
    w=np.loadtxt(B+'spec/dl/bosz/bosz2024_wave_r50000.txt'); a=np.load(B+'spec/dl/bosz/bosz2024_mp_t5000_g+4.5_m-1.00_a+0.25_c+0.00_v1_r50000_resam.txt.gz.npz')['a']; w=w[:len(a)]; k=(w>4300)&(w<6950); return np.log(w[k]),a[k,0]/a[k,1]-1
def harps(n,cache={}):
    if n in cache: return cache[n]
    d=fits.open(FI[n])[1].data; w=np.asarray(d['WAVE'][0],float); f=np.asarray(d['FLUX'][0],float); x=np.arange(np.log(4350),np.log(6900),DX); y=np.interp(x,np.log(w),f)
    # pseudo-continuum: 92nd percentile in 700 km/s, smoothed
    y5=y[:len(y)//5*5].reshape(-1,5).mean(1); c=gaussian_filter1d(percentile_filter(y5,92,141),60); c=np.interp(x,x[2::5][:len(c)],c); r=np.where(c>0,y/np.where(c>0,c,1)-1,0); r=np.clip(r,-1,.05)
    bad=(np.exp(x)>5299)&(np.exp(x)<5341); r[bad]=0         # detector gap
    bx,by=bosz(); k=(np.exp(x)>5000)&(np.exp(x)<5290); vs=np.arange(-400,400.1,.5); cc=np.array([np.dot(r[k],np.interp(x[k]-v/C,bx,by)) for v in vs]); i=cc.argmax(); p=np.polyfit(vs[i-4:i+5],cc[i-4:i+5],2); v0=-p[1]/2/p[0]
    r=np.interp(x+v0/C,x,r); cache[n]=(x,r,v0); return cache[n]
def tpl(n,vs=0,fw=4.3):
    x,r,v0=harps(n); r=gaussian_filter1d(r,fw/2.3548) if fw else r
    return x,(np.convolve(r,rot(vs),'same') if vs>0 else r)
if __name__=='__main__':
    for n in FI: x,r,v=harps(n); print(n,'velocity against the model %.2f km/s'%v,'mean depth',-r.mean())
