"""tmpl.py: BOSZ templates -> normalised lines on a log grid; vsini and Gaussian broadening."""
import numpy as np,glob,os
CC=299792.458
B=os.environ.get('SPEC','work/spec/dl/bosz/')
_w=None
def wave():
    global _w
    if _w is None: _w=np.loadtxt(B+'bosz2024_wave_r50000.txt')
    return _w
def load(T,g='4.5',lo=3800,hi=17100):
    f=glob.glob(B+'*_t%d_g+%s_*.txt.gz'%(T,g))[0]; c=f+'.npz'
    if not os.path.exists(c): a=np.loadtxt(f); np.savez(c,a=a[:,:2].astype('f8'))
    a=np.load(c)['a']; w=wave()[:len(a)]; k=(w>lo)&(w<hi); return w[k],a[k,0],a[k,1]      # wave, flux, continuum
def rotk(vs,dv,eps=.6):
    n=int(np.ceil(vs/dv)); u=np.arange(-n,n+1)*dv/vs; k=np.where(np.abs(u)<1,2*(1-eps)*np.sqrt(np.maximum(1-u*u,0))+np.pi*eps/2*(1-u*u),0); return k/k.sum()
def logspec(T,lo,hi,dv,vs=0,fwhm=0,g='4.5'):
    """r-1 on x=ln(lam) grid step dv/c, broadened by v sin i and a Gaussian of fwhm km/s (on top of R=50000 of the grid)"""
    w,f,c=load(T,g,lo*.995,hi*1.005); x=np.arange(np.log(lo*.997),np.log(hi*1.003),dv/CC); y=np.interp(x,np.log(w),f/c)-1
    if vs>0: y=np.convolve(y,rotk(vs,dv),'same')
    if fwhm>0: s=fwhm/2.3548/dv; q=np.arange(-int(5*s)-1,int(5*s)+2); k=np.exp(-.5*(q/s)**2); y=np.convolve(y,k/k.sum(),'same')
    return x,y
