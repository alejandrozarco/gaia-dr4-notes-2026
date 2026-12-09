"""N3 test: T14 ~ a + b*(year-2022) + c*(CROWDSAP-mean), per family, sec (PDC) and sap variants."""
import json,sys,numpy as np
d=json.load(open(sys.argv[1]))
for var in ('sec','sap'):
  for fam in ('freeA','fixA'):
    S=[s for s in d['real']['sectors'] if not s[var][fam].get('edge')]
    y=np.array([s[var][fam]['T14'] for s in S]); e=np.array([0.5*(s[var][fam]['T14_hi']-s[var][fam]['T14_lo']) for s in S])
    t=np.array([s['year']-2022 for s in S]); c=np.array([s['crowd'] for s in S]); c=c-c.mean()
    for lab,X in (('time',np.c_[np.ones_like(t),t]),('time+crowd',np.c_[np.ones_like(t),t,c]),('crowd only',np.c_[np.ones_like(t),c])):
        w=1/e**2; C=np.linalg.inv(X.T@(X*w[:,None])); p=C@(X.T@(w*y)); r=(y-X@p)/e; pe=np.sqrt(np.diag(C))
        print(f'{var}.{fam} {lab}: coefs {np.round(p[1:],3)} +- {np.round(pe[1:],3)} z {np.round(p[1:]/pe[1:],2)} chi2 {(r**2).sum():.1f}/{len(y)-X.shape[1]}')
