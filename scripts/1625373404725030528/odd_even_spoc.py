# Odd and even depths in SPOC's own detrended light curve (data validation time series, sectors 14-86), and what SPOC's reports print.
# Usage: python odd_even_spoc.py DVT_FITS [DVR_XML ...]
import sys,re,os,numpy as np
from astropy.io import fits
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from odd_even_third import PH,P,T14,corr,uncorr,predicted,good,measure,maskreal
h=fits.open(sys.argv[1]); d=h[1].data; g=lambda k:np.array(d[k],float); t=g('TIME'); Ts,Ps=h[1].header['TEPOCH'],h[1].header['TPERIOD']; exp=10/1440.
q=np.isfinite(t)&np.isfinite(g('LC_DETREND')); T=t[q]; F=g('LC_DETREND')[q]*1e6
def Dval(t,f,n,tcs):
    r=np.array([(N%2,)+measure(t,f,tc,exp,5/24.,1) for N,tc in zip(n,tcs) if t[0]<=tc<=t[-1] and good(t,tc,exp)]); med=np.median(r[:,1]); s=1.4826*np.median(abs(r[:,1]-med)); r=r[abs(r[:,1]-med)<5*s]; w=1/r[:,2]**2
    m=[np.sum((w*r[:,1])[r[:,0]==k])/w[r[:,0]==k].sum() for k in (1,0)]; return m[0]-m[1],m,len(r)
nl=np.arange(int((T[0]-Ts)/Ps)-1,int((T[-1]-Ts)/Ps)+2); nt,tt=predicted(T)
print('light_curve,ephemeris,n,odd_ppm,even_ppm,odd_minus_even_ppm,error_ppm,errors')
for nm,n,fn in (('linear (SPOC)',nl,lambda p:Ts+(nl+p)*Ps),('light-travel delay',nt,lambda p:uncorr(corr(tt)+p*P))):
    D0,m,k=Dval(T,F,n,fn(0)); mk=maskreal(T,np.sort(fn(0)),exp,20/1440. if nm[1]=='i' and nm[2]=='n' else 0.); e=np.sqrt(np.mean([Dval(T[mk],F[mk],n,fn(p))[0]**2 for p in PH]))
    print('SPOC LC_DETREND,%s,%d,%.0f,%.0f,%.1f,%.1f,%.1f'%(nm,k,*m,D0,e,D0/e))
w,m=g('LC_WHITE'),g('MODEL_WHITE'); i=np.isfinite(w)&np.isfinite(m)&np.isfinite(t); k=np.round((t[i]-Ts)/Ps).astype(int); w,m=w[i],m[i]; r=[]
for o in (1,0): j=k%2==o; r+=[(w[j]@m[j])/(m[j]@m[j]),np.std(w)/np.sqrt(m[j]@m[j])]
print('# SPOC LC_WHITE, amplitude on SPOC\'s own whitened model: odd %.3f +- %.3f, even %.3f +- %.3f, difference %.3f +- %.3f'%(*r,r[0]-r[2],np.hypot(r[1],r[3])))
if len(sys.argv)>2: print('report,odd_depth_ppm,odd_error_ppm,odd_snr,even_depth_ppm,even_error_ppm,even_snr,all_depth_ppm')
for f in sys.argv[2:]:
    s=open(f,errors='replace').read(); v=[]
    for tag in ('odd','even','all'):
        x=re.search('<dv:%sTransitsFit.*?</dv:%sTransitsFit>'%(tag,tag),s,re.S).group(0); a=re.search(r'name="transitDepthPpm" uncertainty="([^"]*)" value="([^"]*)"',x); v+=[a.group(2),a.group(1),re.search(r'modelFitSnr="([^"]*)"',x).group(1)]
    print(os.path.basename(f)+','+','.join(v[:7]))
