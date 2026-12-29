# Second check (did NOT pass its rule): spline baseline and trapezoid transit fitted together, per sector.
# Usage: python odd_even_second.py FOLDER_SPOC_2MIN FOLDER_TESS_SPOC_FFI [KNOT_STEP_DAYS]   (0.75 d was fixed beforehand; 0.5, 0.3 and 0.2 d were tried after the result)
import glob,sys,numpy as np
from astropy.io import fits
from scipy.interpolate import BSpline
from scipy.optimize import minimize
from scipy.signal import medfilt
Po,Tp,e,w,K=1375.236,2457846.68083,.47694719,np.radians(104.12269),9.7975614
def delay(jd):   # light-travel delay of the RV star, days (Newton iteration)
    M=2*np.pi*((jd-Tp)/Po); M=np.mod(M+np.pi,2*np.pi)-np.pi; E=M+e*np.sin(M)
    for _ in range(12): E=E-(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    a=K*np.sqrt(1-e*e)*Po/(2*np.pi)/299792.458
    return a*(np.sin(w)*(np.cos(E)-e)+np.cos(w)*np.sqrt(1-e*e)*np.sin(E))
def design(t,step):
    kn=[t[0]-1e-6]; B=[]
    seg=np.split(np.arange(len(t)),np.where(np.diff(t)>.5)[0]+1); cols=[]
    for s in seg:
        if len(s)<20: continue
        n=max(1,int(round((t[s[-1]]-t[s[0]])/step))); k=np.linspace(t[s[0]]-1e-6,t[s[-1]]+1e-6,n+1); kk=np.r_[[k[0]]*3,k,[k[-1]]*3]
        D=BSpline.design_matrix(t[s],kk,3).toarray(); C=np.zeros((len(t),D.shape[1])); C[s]=D; cols.append(C)
    C=np.hstack(cols); return C[:,(C**2).sum(0)>1e-8]
def load(pat,col='PDCSAP_FLUX'):
    out=[]
    for f in sorted(glob.glob(pat)):
        with fits.open(f,memmap=False) as h:
            d=h[1].data; q=(d['QUALITY']==0)&np.isfinite(d[col])&np.isfinite(d['TIME']); t=np.array(d['TIME'][q],float)+2457000; y=np.array(d[col][q],float); ex=np.median(np.diff(t)); sec=int(h[0].header['SECTOR'])
        y=y/np.median(y)-1; r=y-medfilt(y,2*int(.25/ex/2)+1 if ex<.01 else 7); s=1.4826*np.median(abs(r)); g=abs(r)<5*s+(6e-4 if ex<.01 else 5e-4); t,y=t[g],y[g]
        seg=np.split(np.arange(len(t)),np.where(np.diff(t)>.5)[0]+1); ok=np.concatenate([s_ for s_ in seg if len(s_)>=20]); out.append([sec,t[ok],y[ok],ex])
    return out
def trap(x,h,fl):     # x in days from mid-transit, half total h, flat fraction fl
    return np.clip((h-abs(x))/(h*(1-fl)),0,1)
class Set:
    def __init__(s,data,step=.75):
        s.S=[]
        for sec,t,y,ex in data:
            Q,_=np.linalg.qr(design(t,step)); r=y-Q@(Q.T@y); sig=1.4826*np.median(abs(r-np.median(r))); s.S.append(dict(sec=sec,t=t,tc=t+1.56*delay(t),y=y,Q=Q,r=r,sig=sig,ex=ex))
        s.step=step
    def templ(s,d,p,sh=0):
        T0,P,h,fl=p; x=(d['tc']-T0)/P-sh; n=np.round(x); u=(x-n)*P
        if d['ex']<.01: m=trap(u,h,fl)
        else: m=np.mean([trap(u+q*d['ex'],h,fl) for q in (np.arange(15)-7)/15],0)
        return m,n%2==1
    def chi(s,p):         # gain in chi2 with one common depth
        a=b=0
        for d in s.S:
            m,_=s.templ(d,p); m=-m; mp=m-d['Q']@(d['Q'].T@m); a+=mp@mp/d['sig']**2; b+=mp@d['r']/d['sig']**2
        return b*b/a*np.sign(b),b/a
    def two(s,p,sh=0,masked=False,inj=0,per=False):
        N=np.zeros((2,2)); V=np.zeros(2); R=[]
        for d in s.S:
            m,odd=s.templ(d,p,sh); y=d['y']; Q=d['Q']; r=d['r']; T=np.array([-m*odd,-m*~odd]).T
            if masked:
                if 'Qm' not in d:
                    x=(d['tc']-p[0])/p[1]; g=abs(x-np.round(x))*p[1]>(p[2]+(0 if d['ex']<.01 else .011)); C=design(d['t'],s.step)[g]; C=C[:,(C**2).sum(0)>1e-3]; U,sv,_=np.linalg.svd(C,full_matrices=False); d['g']=g; d['Qm']=U[:,sv>1e-4*sv[0]]; d['rm']=y[g]-d['Qm']@(d['Qm'].T@y[g])
                T=T[d['g']]; Q=d['Qm']; r=d['rm']
            Tpj=T-Q@(Q.T@T); r2=r+(Tpj[:,0]*inj if inj else 0); n=Tpj.T@Tpj/d['sig']**2; v=Tpj.T@r2/d['sig']**2; N+=n; V+=v
            if per: q=np.linalg.solve(n,v); c=np.linalg.inv(n); R.append((d['sec'],q[0],q[1],(c[0,0]+c[1,1]-2*c[0,1])**.5,d['S'] if 'S' in d else d['t'].mean()))
        x=np.linalg.solve(N,V); return (x,R) if per else x
    def fit(s,p0):
        best=max((s.chi((p0[0]+a/1440,p0[1]+b*1e-6,p0[2],p0[3]))[0],a,b) for a in range(-16,17,4) for b in range(-9,10,3)); p=np.array([p0[0]+best[1]/1440,p0[1]+best[2]*1e-6,p0[2],p0[3]]); sc=np.array([2/1440,1e-6,.002,.1])
        f=lambda q:-s.chi((p[0]+q[0]*sc[0],p[1]+q[1]*sc[1],max(.006,p[2]+q[2]*sc[2]),min(.9,max(0,p[3]+q[3]*sc[3]))))[0]
        q=minimize(f,np.zeros(4),method='Nelder-Mead',options=dict(maxiter=90,xatol=.02,fatol=.05)).x; return (p[0]+q[0]*sc[0],p[1]+q[1]*sc[1],max(.006,p[2]+q[2]*sc[2]),min(.9,max(0,p[3]+q[3]*sc[3])))
def report(nm,s,p,sh=60):
    x,R=s.two(p,per=True); Z=np.array([s.two(p,c,True) for c in np.linspace(.09,.91,sh)]); D=(Z[:,0]-Z[:,1]); er=np.std(D); d=x[0]-x[1]
    print('%s: odd %.0f even %.0f ppm; odd-even %.0f +- %.0f (%.1f errors); shifted phases mean %.0f, largest %.0f, single depth scatter %.0f'%(nm,x[0]*1e6,x[1]*1e6,d*1e6,er*1e6,d/er,D.mean()*1e6,abs(D).max()*1e6,np.std(Z)*1e6)); return x,R,er
if __name__=='__main__':
    step=float(sys.argv[3]) if len(sys.argv)>3 else .75
    A=Set(load(sys.argv[1]+'/*.fits'),step); print('A sectors',len(A.S),'points',sum(len(d['y']) for d in A.S)); p=A.fit((2459663.314282541-12/1440,.586031,.018,.3)); g,c=A.chi(p)
    print('common depth %.0f ppm, chi2 gain %.0f, P %.7f T0 %.4f total %.2f h flat %.2f'%(c*1e6,g,p[1],p[0],p[2]*48,p[3]))
    x,R,er=report('A',A,p); y=A.two(p,inj=75e-6); print('injected +75 on odd: odd-even %.0f'%((y[0]-y[1])*1e6)); q=(p[0]+p[1],)+tuple(p[1:]); y=A.two(q); print('parity swapped: %.0f'%((y[0]-y[1])*1e6))
    f=er/ (1/sum(1/r[3]**2 for r in R))**.5; sc=np.array([r[0] for r in R]); dd=np.array([r[1]-r[2] for r in R]); ee=np.array([r[3] for r in R])*max(1,f); tt=np.array([r[4] for r in R])
    print('error factor %.2f'%f); print('per sector odd-even:',' '.join('%d:%.0f+-%.0f'%(a,b*1e6,c*1e6) for a,b,c in zip(sc,dd,ee))); w_=1/ee**2; m=(dd*w_).sum()/w_.sum(); print('constant: chi2 %.1f for %d'%(((dd-m)**2*w_).sum(),len(dd)-1)); X=np.array([np.ones_like(tt),(tt-tt.mean())/365.25]).T; C=np.linalg.inv((X*w_[:,None]).T@X); b=C@(X*w_[:,None]).T@dd; print('slope %.0f +- %.0f ppm per year, chi2 %.1f'%(b[1]*1e6,C[1,1]**.5*1e6,(((dd-X@b)**2)*w_).sum()))
    if glob.glob(sys.argv[2]+'/*.fits'):
        B=Set(load(sys.argv[2]+'/*.fits'),step); print('B sectors',[d['sec'] for d in B.S],'points',sum(len(d['y']) for d in B.S)); print('B common depth %.0f ppm'%(B.chi(p)[1]*1e6)); report('B',B,p)
