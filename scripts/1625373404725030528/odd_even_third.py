# Third check (own code and rule, written without knowing the first two results) and common functions.
# Every transit: depth x trapezoid + polynomial, least squares; odd - even with sector means free; error = largest of fit,
# bootstrap and the rms of the same quantity at 33 phases outside transit.
# Usage: python odd_even_third.py FOLDER_SPOC_2MIN FOLDER_TESS_SPOC_FFI [OUT_FOLDER]
import glob, sys, os, numpy as np
from astropy.io import fits
from scipy.ndimage import median_filter
PO,TP,EC,W3,K3=1375.236,2457846.6808-2457000,0.47695,np.radians(104.123),9.79756   # DR4 SB1 orbit
FAC=1.56                                                                           # -s of this note
T0,P=2663.3067702407557,0.5860300071931421                                         # BJD-2457000 and d, refitted with the delay taken out
T14,T12=0.04266441105995134,0.015634679864229194                                   # total duration and ingress, d (common to odd and even)
PH=np.round(np.arange(0.18,0.8201,0.02),2)
METH={'line5h':(5,1),'line2h':(2,1),'parab3h':(3,2),'cubic6h':(6,3)}               # half window (h), polynomial order; the first is the one of the rule
def tau(t):
    M=2*np.pi*(((t-TP)/PO)%1.0); E=M+EC*np.sin(M)
    for _ in range(60): E=E-(E-EC*np.sin(E)-M)/(1-EC*np.cos(E))
    a=K3*np.sqrt(1-EC**2)*PO/(2*np.pi*299792.458)
    return a*(np.sin(W3)*(np.cos(E)-EC)+np.cos(W3)*np.sqrt(1-EC**2)*np.sin(E))
def corr(t): return t+FAC*tau(t)
def uncorr(tc):
    t=np.array(tc,float)
    for _ in range(30): t=tc-FAC*tau(t)
    return t
def load(folder,n):
    out=[]
    for fn in sorted(glob.glob(folder+'/*.fits')):
        with fits.open(fn) as h:
            d=h[1].data; t=np.array(d['TIME'],float); f=np.array(d['PDCSAP_FLUX'],float); q=np.array(d['QUALITY']); s=int(h[0].header['SECTOR'])
        g=np.isfinite(t)&np.isfinite(f)&(q==0); t,f=t[g],f[g]; f=(f/np.median(f)-1)*1e6
        r=f-median_filter(f,n,mode='nearest'); sd=1.4826*np.median(abs(r-np.median(r))); k=abs(r)<5*sd; out.append((s,t[k],f[k]))
    return out
def trap(dt): return -np.clip((T14/2-np.abs(dt))/T12,0,1)
def templ(dt,exp):
    if exp<0.003: return trap(dt)
    return np.mean([trap(dt+u) for u in (np.arange(11)-5)/11*exp],axis=0)
def measure(t,f,tc,exp,W,order,unit=False):
    i0,i1=np.searchsorted(t,[tc-W,tc+W]); x=t[i0:i1]-tc; y=f[i0:i1]
    A=np.vstack([templ(x,exp)]+[(x/W)**k for k in range(order+1)]).T; C=np.linalg.inv(A.T@A); p=C@(A.T@y)
    if unit: return p[0],np.sqrt(C[0,0])
    r=y-A@p; return p[0],np.sqrt(r@r/(len(y)-A.shape[1])*C[0,0])
def good(t,tc,cad,side=1.5/24):
    n=lambda a,b: np.searchsorted(t,b)-np.searchsorted(t,a); h=T14/2
    return n(tc-h,tc+h)>=0.8*T14/cad-0.5 and n(tc-side,tc-h)>=0.7*(side-h)/cad-0.5 and n(tc+h,tc+side)>=0.7*(side-h)/cad-0.5
def predicted(t):
    c=corr(t); n=np.arange(int(np.ceil((c.min()-T0)/P)),int(np.floor((c.max()-T0)/P))+1); return n,uncorr(T0+n*P)
def maskreal(t,tcs,exp,extra=0.):
    j=np.clip(np.searchsorted(tcs,t),1,len(tcs)-1); return np.minimum(abs(t-tcs[j]),abs(t-tcs[j-1]))>T14/2+10/1440.+exp/2+extra
def D(r,w):          # weighted slope on +-1/2 with a free mean for each sector
    p=np.where(r[:,2]%2==1,.5,-.5); Wt=1/w**2; _,i=np.unique(r[:,1],return_inverse=True); sw=np.bincount(i,Wt)
    pp=p-(np.bincount(i,Wt*p)/sw)[i]; yy=r[:,4]-(np.bincount(i,Wt*r[:,4])/sw)[i]; q=np.sum(Wt*pp*pp); return np.sum(Wt*pp*yy)/q,1/np.sqrt(q)
def main():
    out=sys.argv[3] if len(sys.argv)>3 else None; rng=np.random.default_rng(11); rows={m:{p:[] for p in [0.0]+list(PH)} for m in METH}; prof=[]
    for si,(folder,exp,nmed) in enumerate(((sys.argv[1],2/1440.,31),(sys.argv[2],30/1440.,7))):
        for sec,t,f in load(folder,nmed):
            n,tcs=predicted(t); k=maskreal(t,tcs,exp)
            for p in [0.0]+list(PH):
                tt,ff=(t,f) if p==0 else (t[k],f[k]); cen=tcs if p==0 else uncorr(corr(tcs)+p*P)
                for N,tc in zip(n,cen):
                    if not good(tt,tc,exp): continue
                    for m,(W,o) in METH.items(): rows[m][p].append((si,sec,N,tc)+measure(tt,ff,tc,exp,W/24.,o,True))
                    if p==0 and si==0:      # profile: straight line from the points outside transit within 2.5 h
                        i0,i1=np.searchsorted(t,[tc-2.5/24,tc+2.5/24]); x=(t[i0:i1]-tc)*24; y=f[i0:i1]; u=abs(x)>T14*12+.15; c=np.polyfit(x[u],y[u],1); prof+=[(N%2,a,b) for a,b in zip(x,y-np.polyval(c,x))]
    print('method,set,n_odd,n_even,odd_ppm,even_ppm,odd_minus_even_ppm,error_ppm,errors,largest_at_other_phases_ppm')
    for m in METH:
        R={p:np.array(v) for p,v in rows[m].items()}; F=np.vstack([R[p] for p in PH]); K={}
        for s in np.unique(F[:,1]): x=(F[:,4]/F[:,5])[F[:,1]==s]; K[s]=1.4826*np.median(abs(x-np.median(x)))
        def clean(r):
            w=r[:,5]*np.array([K[s] for s in r[:,1]]); keep=np.ones(len(r),bool)
            for s in np.unique(r[:,1]): i=r[:,1]==s; keep[i]=abs(r[i,4]-np.median(r[i,4]))<4*w[i]
            return r[keep],w[keep]
        R={p:clean(r) for p,r in R.items()}; res={}
        for S,sel in (('2min',lambda r:r[:,0]==0),('30min',lambda r:r[:,0]==1),('both sets',lambda r:r[:,0]>=0),('before BTJD 2673',lambda r:r[:,3]<2673),('after BTJD 2673',lambda r:r[:,3]>=2673)):
            r,w=R[0.0]; i=sel(r); r,w=r[i],w[i]; d,ea=D(r,w); idx=[np.where(r[:,1]==s)[0] for s in np.unique(r[:,1])]
            b=[]
            for _ in range(300): j=np.concatenate([rng.choice(q,len(q)) for q in idx]); b.append(D(r[j],w[j])[0])
            fd=np.array([D(R[p][0][sel(R[p][0])],R[p][1][sel(R[p][0])])[0] for p in PH]); e=max(ea,np.std(b),np.sqrt(np.mean(fd**2))); o=r[:,2]%2==1; g=lambda k:np.sum((r[k,4]/w[k]**2))/np.sum(1/w[k]**2)
            res[S]=(d,e); print('%s,%s,%d,%d,%.0f,%.0f,%.1f,%.1f,%.1f,%.0f'%(m,S,o.sum(),(~o).sum(),g(o),g(~o),d,e,abs(d)/e,abs(fd).max()))
        a,b=res['2min'],res['30min']; W=np.array([1/a[1]**2,1/b[1]**2]); d=(W@[a[0],b[0]])/W.sum(); e=W.sum()**-.5; print('%s,combined 2min and 30min,,,,,%.1f,%.1f,%.1f,'%(m,d,e,d/e))
        if m=='line5h':
            r,w=R[0.0]; print('# depth by N mod 4 (ppm, fit errors): '+', '.join('%d: %.0f +- %.0f'%(j,np.sum((r[:,4]/w**2)[r[:,2]%4==j])/np.sum((1/w**2)[r[:,2]%4==j]),np.sum((1/w**2)[r[:,2]%4==j])**-.5) for j in range(4)))
            if out:
                with open(os.path.join(out,'10b_odd_even_sectors.csv'),'w') as fh:
                    fh.write('sector,cadence_min,n_transits,odd_minus_even_ppm,fit_error_ppm\n')
                    for s in np.unique(r[:,1]): k=r[:,1]==s; d,e=D(r[k],w[k]); fh.write('%d,%d,%d,%.1f,%.1f\n'%(s,2 if r[k][0,0]==0 else 30,k.sum(),d,e))
    if out:
        q=np.array(prof); b=np.arange(-2.5,2.51,.125)
        with open(os.path.join(out,'10c_odd_even_profile.csv'),'w') as fh:
            fh.write('hours_from_mid_transit,odd_ppm,odd_error_ppm,even_ppm,even_error_ppm\n')
            for lo,hi in zip(b,b[1:]):
                v=[]
                for k in (1,0): y=q[(q[:,0]==k)&(q[:,1]>=lo)&(q[:,1]<hi),2]; med=np.median(y); y=y[abs(y-med)<5*1.4826*np.median(abs(y-med))]; v+=[y.mean(),y.std()/len(y)**.5]
                fh.write('%.4f,%.1f,%.1f,%.1f,%.1f\n'%((lo+hi)/2,*v))
if __name__=='__main__': main()
