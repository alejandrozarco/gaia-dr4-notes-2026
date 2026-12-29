# First check: mean depth of odd and even transits, one straight line per transit. Usage: python odd_even_first.py FOLDER_WITH_SPOC_2MIN_LIGHT_CURVES
import glob,numpy as np,math,sys
from astropy.io import fits
P,T0=0.5860259956186856,2459663.314282541; S=-1.56
Po,Tp,e,w,K=1375.2360124421684,2457846.6808251175,0.4769471934991761,104.12268947991284,9.797561399628092
def tau(jd):
    M=2*np.pi*(((jd-Tp)/Po)%1); E=M.copy()
    for _ in range(60): E=E-(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    f=2*np.arctan2(np.sqrt(1+e)*np.sin(E/2),np.sqrt(1-e)*np.cos(E/2)); a=K*Po*86400/(2*np.pi)*np.sqrt(1-e*e)
    return a*(1-e*e)/(1+e*np.cos(f))*np.sin(f+math.radians(w))/299792.458/86400
D=[]
for f in sorted(glob.glob(sys.argv[1]+'/*.fits')):
    h=fits.open(f,memmap=False); d=h[1].data; sec=h[0].header['SECTOR']; g=(d['QUALITY']==0)&np.isfinite(d['PDCSAP_FLUX'])&np.isfinite(d['TIME'])
    t=np.array(d['TIME'][g],float)+2457000; y=np.array(d['PDCSAP_FLUX'][g],float); D.append((sec,t,y/np.median(y)))
print('sectors',[x[0] for x in D],'points',sum(len(x[1]) for x in D))
# zero point and slope of the shifted times: grid on the stacked depth
tt=np.concatenate([x[1] for x in D]); yy=np.concatenate([x[2] for x in D]); tc=tt-S*tau(tt)
def stack(t0,p):
    ph=((tc-t0)/p+.5)%1-.5; i=abs(ph)<.02; o=(abs(ph)>.06)&(abs(ph)<.18); return yy[o].mean()-yy[i].mean()
best=max((stack(T0+a/1440,P+b*1e-6),a,b) for a in np.arange(-16,16.1,2) for b in np.arange(-10,10.1,1)); print('stack depth %.0f ppm at dt0 %.0f min, dP %.0fe-6 d'%(best[0]*1e6,best[1],best[2]))
t0=T0+best[1]/1440; p=P+best[2]*1e-6
def depths(shift=0,inj=0):
    R=[]
    for sec,t,y in D:
        x=(t-S*tau(t)-t0)/p-shift; n=np.round(x).astype(int); ph=x-n
        i=abs(ph)<.02; o=(abs(ph)>.06)&(abs(ph)<.18)
        for k in np.unique(n):
            a=i&(n==k); b=o&(n==k)
            if a.sum()>=12 and b.sum()>=60:
                l=b&(ph<0); r=b&(ph>0)
                if l.sum()<20 or r.sum()<20: continue
                c=np.polyfit(ph[b],y[b],1); dep=np.polyval(c,ph[a]).mean()-y[a].mean()
                R.append((sec,k,dep+(inj if k%2 else 0),a.sum()))
    return np.array(R)
def test(R):
    o=R[:,1]%2==1; r=[]
    for m in(o,~o):
        d=R[m,2]; med=np.median(d); s=1.4826*np.median(abs(d-med)); q=abs(d-med)<5*s; d=d[q]; w=R[m,3][q]; mu=(d*w).sum()/w.sum(); r+= [mu,math.sqrt(((d-mu)**2*w*w).sum())/w.sum(),len(d)]
    return r,(r[0]-r[3])/math.hypot(r[1],r[4])
R=depths(); r,z=test(R); print('odd %.0f +- %.0f ppm (n %d), even %.0f +- %.0f (n %d); raw z %.2f'%(r[0]*1e6,r[1]*1e6,r[2],r[3]*1e6,r[4]*1e6,r[5],z))
Z=[]; 
for s in np.linspace(.09,.91,40): Z.append(test(depths(s))[1])
f=max(1,np.std(Z)); print('shifted phases: z mean %.2f scatter %.2f max %.2f'%(np.mean(Z),np.std(Z),np.abs(Z).max())); print('scaled z %.2f; difference %.0f +- %.0f ppm = %.1f +- %.1f %% of the mean'%(z/f,(r[0]-r[3])*1e6,math.hypot(r[1],r[4])*f*1e6,200*(r[0]-r[3])/(r[0]+r[3]),200*math.hypot(r[1],r[4])*f/(r[0]+r[3])))
for nm,m in(('first half',R[:,0]<np.median(np.unique(R[:,0]))),('second half',R[:,0]>=np.median(np.unique(R[:,0])))):
    a,q=test(R[m]); print(nm,'odd %.0f even %.0f ppm z %.2f scaled %.2f'%(a[0]*1e6,a[3]*1e6,q,q/f))
mean=(r[0]+r[3])/2; a,q=test(depths(0,.15*mean)); print('injected +15%% on odd: z %.2f scaled %.2f (without: %.2f)'%(q,q/f,z/f))
