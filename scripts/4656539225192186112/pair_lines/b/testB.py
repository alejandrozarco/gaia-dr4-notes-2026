import sys,glob,pickle; sys.path.insert(0,sys.argv[1]); from kin import *; from eng import two; from astropy.io import fits; from scipy.ndimage import uniform_filter1d,gaussian_filter1d
from tm import rot
B0='work/'; NP=8575; XG=np.log(10)*(4.179+6e-6*np.arange(NP)); DP=6e-6*np.log(10)*C; CH=[(245,3260),(3600,6070),(6360,8320)]; HW=181
BAD=sum(1<<b for b in (0,1,2,3,4,5,6,7,12,13)); chip=np.full(NP,-1)
for i,(a,b) in enumerate(CH): chip[a:b]=i
def hp(y,g):
    o=np.zeros_like(y); g=g.astype(float)
    for a,b in CH: o[...,a:b]=y[...,a:b]-uniform_filter1d(y[...,a:b]*g[...,a:b],HW,axis=-1,mode='nearest')/np.maximum(uniform_filter1d(g[...,a:b],HW,axis=-1,mode='nearest'),.02)
    return o
def nor(f,e,m):
    f=np.nan_to_num(np.asarray(f,float)); e=np.nan_to_num(np.asarray(e,float)); g=(chip>=0)&(f>0)&(e>0)&((np.asarray(m).astype('int64')&BAD)==0)
    if g.sum()<5500: return None
    y=np.zeros(NP)
    for a,b in CH:
        k=g[a:b]
        if k.sum()<1200: return None
        k&=(e[a:b]/np.maximum(f[a:b],1e-9))<4*np.median(e[a:b][k]/f[a:b][k]); c=uniform_filter1d(np.where(k,f[a:b],0),HW,mode='nearest')/np.maximum(uniform_filter1d(k.astype(float),HW,mode='nearest'),.02); c=np.maximum(c,1e-9); q=f[a:b]/c-1; k&=q<.2; y[a:b]=np.where(k,q,0); e[a:b]=e[a:b]/c; g[a:b]=k
    return hp(y,g)*g,np.where(g,1/np.maximum(e,.004)**2,0.)
L=[];LW=[];ID=[]
for d in pickle.load(open(B0+'spec/dl/apfield.pkl','rb')):
    r=nor(d['flux'][0],d['err'][0],d['mask'][0])
    if r is not None and float(d['snr'])>60: L.append(r[0]);LW.append(r[1]);ID.append(d['apogee_id'])
L=np.array(L);LW=np.array(LW); med=np.median(L,0); LF=np.where(LW>0,L,med); print('field giants',len(L),'target in it','2M04261982-6748234' in ID)
k=[i for i,x in enumerate(ID) if x!='2M04261982-6748234']; L,LW,LF=L[k],LW[k],LF[k]; ID=[ID[i] for i in k]
# target from the visit file, native pixels
h=fits.open(B0+'spec/dl/apogee/asVisit-dr17-11511-58506-268.fits'); f,e,m,wv=[np.asarray(h[i].data).T for i in (1,2,3,4)]; f=f.astype(float);e=e.astype(float); T11=h[11].data; print('header BC, VHELIO',[(x,T11[x][0]) for x in T11.columns.names if x in('BC','VHELIO','VREL','VRAD','VHELIOBARY')])
def onto(v,par=None):
    fo=np.zeros(NP);eo=np.zeros(NP);mo=np.ones(NP,'i8')
    for c in range(3):
        l=np.log(wv[:,c])-v/C; o=l.argsort(); l=l[o]; ff,ee,mm=f[o,c],e[o,c],m[o,c]; ok=(mm.astype('i8')&BAD)==0; ok&=(ff>0)&(ee>0)
        lo,hi=np.searchsorted(XG,(l[5],l[-5])); q=slice(lo,hi); fo[q]=np.interp(XG[q],l[ok],ff[ok]); eo[q]=np.interp(XG[q],l[ok],ee[ok]); mo[q]=np.interp(XG[q],l,(~ok).astype(float))>.3
    return fo,eo,mo.astype(int)
vs=np.arange(100,220,1.); cc=[]
for v in vs: r=nor(*onto(v)); cc.append((r[0]*med).sum() if r else 0)
cc=np.array(cc); i=cc.argmax(); p=np.polyfit(vs[i-3:i+4],cc[i-3:i+4],2); v0=-p[1]/2/p[0]; print('giant in the observer frame %.2f km/s; orbit %.2f; so barycentric correction would be %.2f'%(v0,vg(2458506.537),vg(2458506.537)-v0))
from astropy.coordinates import SkyCoord,EarthLocation; import astropy.units as u_; from astropy.time import Time; from astropy.utils import iers; iers.conf.auto_download=False
loc=EarthLocation.from_geodetic(-70.6926*u_.deg,-29.0146*u_.deg,2380*u_.m); print('astropy barycentric correction %.2f'%SkyCoord(66.58264,-67.80634,unit='deg').radial_velocity_correction(obstime=Time(2458506.537,format='jd'),location=loc).to(u_.km/u_.s).value)
yt,wt=nor(*onto(v0)); lamobs=np.exp(XG+v0/C)
DW=[];DN=[]
for ff in sorted(glob.glob(B0+'skept_spec/dl/apdw/*.fits')):
    q=fits.open(ff); r=nor(np.atleast_2d(q[1].data)[0],np.atleast_2d(q[2].data)[0],np.atleast_2d(q[3].data)[0])
    if r is None: continue
    sh=np.arange(-6,7); 
    DW.append(np.where(r[1]>0,r[0],0)); DN.append(ff[-23:-5])
DW=np.array(DW); print('dwarfs',DN); U=np.arange(-200,200.1,2.); NU=len(U)
def bank(y,vsini=0):
    if vsini: a=np.arange(NP*4)/4; yy=np.interp(a,np.arange(NP),y); kr=rot(vsini/(DP/4)); y=np.convolve(yy,kr,'same')[::4]
    return hp(np.array([np.interp(XG-a/C,XG,y,left=0,right=0) for a in U]),np.ones(NP)*(chip>=0))
s2=None
def fit(y,w,ex,bk,lam=30.,det=None,s2=None,ret=False):
    """ridge on field giants; penalty: each coefficient's prior width 1/sqrt(lam)*... in units of chi"""
    w=w*(chip>=0 if det is None else chip==det); w=np.where(w>0,1/(1/np.maximum(w,1e-9)+(0 if s2 is None else s2)),0)
    keep=np.ones(len(LF),bool); 
    if ex is not None: keep[ex]=False
    mu=LF[keep].mean(0); A=np.c_[(LF[keep]-mu).T,mu,np.gradient(mu),np.gradient(np.gradient(mu))]; m=A.shape[1]
    for it in range(3):
        sq=np.sqrt(w); M=np.r_[A*sq[:,None],np.diag(np.r_[np.full(m-3,np.sqrt(lam)),1e-3,1e-3,1e-3])]; Q,_=np.linalg.qr(M); Y=np.r_[y*sq,np.zeros(m)]; r=Y-Q@(Q.T@Y); k=w>0; sc=1.4826*np.median(abs(r[:NP][k])); w=np.where(abs(r[:NP])>6*sc,0,w)/(sc**2 if it<2 else 1)
    Z=np.c_[bk*sq,np.zeros((NU,m))]; Z=Z-(Z@Q)@Q.T; G=Z@Z.T; b=Z@r; g=np.diag(G); D,la,lb=two(g[:,None],g[None],G,b[:,None],b[None]); D=np.where(abs(U[:,None]-U[None])<14,0,D); D[(abs(U)<14)]=0; D[:,abs(U)<14]=0; i=np.unravel_index(D.argmax(),D.shape); o=dict(D=D[i],ua=U[i[0]],ub=U[i[1]],la=la[i],lb=lb[i],sc=sc,z=b/np.sqrt(g),map=D,mla=la,mlb=lb,g=g)
    if ret: o['r']=r[:NP]; o['w']=w
    return o
def sh(o): return 'best %6.1f at %4.0f %4.0f shares %.4f %.4f scale %.2f'%(o['D'],o['ua'],o['ub'],o['la'],o['lb'],o['sc'])
main=DW.mean(0); bk=bank(main); lam=float(sys.argv[2]) if len(sys.argv)>2 else 30.
# model error per pixel: scatter of the residuals of the field giants
R=[]
for i in range(len(LF)): o=fit(L[i],LW[i],i,bk,lam,ret=True); R.append(np.where(o['w']>0,o['r']/np.sqrt(np.maximum(o['w'],1e-9)),np.nan))
R=np.array(R); s2=(1.4826*np.nanmedian(abs(R),0))**2; s2=np.nan_to_num(s2,nan=1.); s2=np.minimum(s2,1); ii,jj=int(np.argmin(abs(U+92))),int(np.argmin(abs(U-41)))
t0=fit(yt,wt,None,bk,lam,s2=s2,ret=True); print('TARGET mean dwarf',sh(t0),'| at the prediction -92/+42 D %.1f'%t0['map'][ii,jj]); print('z at strongest single velocities',[(float(U[i]),round(float(t0['z'][i]),1)) for i in np.argsort(-t0['z'])[:8]])
for d in range(3): q=fit(yt,wt,None,bk,lam,det=d,s2=s2); print(' detector',d,sh(q),'| D within 6 km/s of the prediction %.1f'%q['map'][ii-3:ii+4,jj-3:jj+4].max(),'z -92 %.1f +42 %.1f'%(q['z'][ii-2:ii+3].max(),q['z'][jj-2:jj+3].max()))
for nm,y in zip(DN,DW): print(' dwarf',nm,sh(fit(yt,wt,None,bank(y),lam,s2=s2)))
for v in (3,5,7,9.5,12,20): print(' turned',v,sh(fit(yt,wt,None,bank(main,v),lam,s2=s2)))
for hw,g in (('blue-moving mask: telluric/sky regions out',wt*(s2<np.nanpercentile(s2[chip>=0],70))),): print(hw,sh(fit(yt,g,None,bk,lam,s2=s2)))
res=[]
for i in range(len(LF)): o=fit(L[i],LW[i],i,bk,lam,s2=s2); res.append((float(o['D']),float(o['ua']),float(o['ub']),float(o['la']),float(o['lb']),ID[i],float(o['map'][ii-3:ii+4,jj-3:jj+4].max())))
dd=np.array([r[0] for r in res]); pp=np.array([r[6] for r in res]); print('CONTROL giants n %d: median %.1f 95%% %.1f; at least the target: %d; near the predicted place median %.1f 95%% %.1f max %.1f'%(len(dd),np.median(dd),np.percentile(dd,95),(dd>=t0['D']).sum(),np.median(pp),np.percentile(pp,95),pp.max())); print(sorted(res)[::-1][:6])
# injections of single dwarfs turned at 0 / 9.5 into quiet field giants
rng=np.random.default_rng(5); q=[i for i in range(len(LF)) if dd[i]<np.percentile(dd,80)]
for vsn in (0,9.5):
    o=[]
    for i in rng.choice(q,40):
        y=DW[rng.integers(len(DW))]; bb=bank(y,vsn); a=ii+int(rng.integers(-3,4)); b=jj+int(rng.integers(-3,4)); yy=L[i]+.025*(bb[a]+bb[b])*(LW[i]>0); r=fit(yy,LW[i],i,bk,lam,s2=s2); r2=fit(yy,LW[i],i,bank(main,9.5),lam,s2=s2); o.append((r['D'],abs(min(r['ua'],r['ub'])-U[a])<5 and abs(max(r['ua'],r['ub'])-U[b])<5,r['la'],r['lb'],r['D']-r2['D']))
    o=np.array(o,float); print('injected .025+.025 v sin i %g: D median %.0f (5-95 %%: %.0f-%.0f), velocities right %.0f %%, shares %.4f %.4f; D(sharp)-D(9.5) median %.1f, range %.1f to %.1f'%(vsn,np.median(o[:,0]),*np.percentile(o[:,0],(5,95)),100*o[:,1].mean(),np.median(o[:,2]),np.median(o[:,3]),np.median(o[:,4]),o[:,4].min(),o[:,4].max()))
np.savez('out/apo.npz',map=t0['map'],U=U,z=t0['z'],r=t0['r'],w=t0['w'],G=XG)
