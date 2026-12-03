import numpy as np, re, glob
D='work/review/dl'
def read_bhac(path):
    b={}; age=None
    for l in open(path):
        m=re.match(r'\s*!\s+t \(Gyr\) =\s+([\d.]+)',l)
        if m: age=float(m.group(1)); b[age]=[]; continue
        l=l.strip()
        if age is not None and l and not l.startswith('!'): b[age].append([float(x) for x in l.split()])
    return {a:np.array(v) for a,v in b.items()}
bu=read_bhac(D+'/bhac15/BHAC15_iso.ukidss')
tr={}
for f in glob.glob(D+'/atmo/x/evolutionary_tracks/ATMO_CEQ/MKO_WISE_IRAC/*_ATMO_CEQ_vega.txt'):
    a=np.loadtxt(f); tr[a[0,0]]=a
ms=np.array(sorted(tr))
def atmo(age):
    return np.array([[np.interp(np.log10(age),np.log10(tr[m][:,1]),tr[m][:,j]) for j in (2,3)] for m in ms])
def inv(m,q,x): o=np.argsort(q); return np.interp(x,q[o],m[o],left=np.nan,right=np.nan)
print('mass (Msun) for logL in [-3.78,-3.68] and Teff in [2000,2150] K')
for age in (0.3,0.4,0.5,0.625):
    a=bu[age]; s=a[:,0]<=0.1
    L=[inv(a[s,0],a[s,2],x) for x in (-3.78,-3.68)]; T=[inv(a[s,0],a[s,1],x) for x in (2000,2150)]
    at=atmo(age); La=[inv(ms,at[:,1],x) for x in (-3.78,-3.68)]; Ta=[inv(ms,at[:,0],x) for x in (2000,2150)]
    print(f' {age:.2f} Gyr  BHAC15 logL {L[0]:.4f}-{L[1]:.4f}  Teff {T[0]:.4f}-{T[1]:.4f} | ATMO logL {La[0]:.4f}-{La[1]:.4f} Teff {Ta[0]:.4f}-{Ta[1]:.4f}')
# age needed for 0.075 Msun to reach logL=-3.73 (ATMO track) and BHAC15
a=tr[0.075]; t=a[:,1]; L=a[:,3]
i=np.where(L<=-3.73)[0]; print('ATMO 0.075 Msun reaches logL=-3.73 at age', t[i[0]] if len(i) else 'never (stellar)', 'Gyr; min logL on track', L.min())
a=tr[0.07]; i=np.where(a[:,3]<=-3.73)[0]; print('ATMO 0.070 reaches logL -3.73 at', a[i[0],1] if len(i) else 'never', 'Gyr')
for age in sorted(bu):
    a=bu[age]; r=a[a[:,0]==0.075]
    if len(r): pass
print('BHAC15 0.075 Msun logL vs age:', [(age, bu[age][bu[age][:,0]==0.075][0,2]) for age in sorted(bu) if age>=0.3 and (bu[age][:,0]==0.075).any()])
print('BHAC15 0.070 Msun logL vs age:', [(age, bu[age][bu[age][:,0]==0.070][0,2]) for age in sorted(bu) if age>=0.3 and (bu[age][:,0]==0.070).any()])
