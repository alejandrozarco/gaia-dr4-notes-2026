"""3-epoch (J2015,K2019,H2023) linking of catalogue detections; linear motion fit; precision vs magnitude. usage: motion3.py F tag"""
import sys, numpy as np, pandas as pd
F, T = sys.argv[1:3]
PM = np.array([117.4, -22.2]) if T == 'alcor' else np.array([119.0, -26.0])
M = pd.read_csv(f'{F}/{T}_epoch_merged.csv')
E = {b: M[M.band == b].reset_index(drop=True) for b in 'JKH'}
# seed on each band, collect nearest in other bands within 2.5" (allows |mu|<~300 mas/yr over 8 yr)
rows = []; seen = set()
for seed in 'JHK':
    for i, r in E[seed].iterrows():
        key = (seed, i)
        if key in seen: continue
        mem = {seed: i}
        for b in 'JKH':
            if b == seed: continue
            D = np.hypot(E[b].xi-r.xi, E[b].eta-r.eta); j = int(D.idxmin()) if len(D) else None
            if j is not None and D[j] < 2.5 and (b, j) not in seen: mem[b] = j
        for b, j in mem.items(): seen.add((b, j))
        q = pd.DataFrame([E[b].loc[j] for b, j in mem.items()])
        rec = dict(nep=len(q), xi=q.xi.mean(), eta=q.eta.mean(), sep_host=np.hypot(q.xi.mean(), q.eta.mean()), J=E['J'].mag[mem['J']] if 'J' in mem else np.nan,
                   K=E['K'].mag[mem['K']] if 'K' in mem else np.nan, H=E['H'].mag[mem['H']] if 'H' in mem else np.nan, gaia=int((q.gaia_id != 0).any()), pp=int(np.bitwise_or.reduce(q.pp.values.astype(int))))
        if len(q) >= 2:
            t = q.yr.values-2019; W = 1/q.sig.values**2; A = np.c_[np.ones(len(t)), t]; Cv = np.linalg.inv(A.T@(A*W[:, None]))
            mx = (Cv@(A.T@(W*q.xi.values)))[1]*1000; my = (Cv@(A.T@(W*q.eta.values)))[1]*1000; s = np.sqrt(Cv[1, 1])*1000
            px = Cv@(A.T@(W*q.xi.values)); py = Cv@(A.T@(W*q.eta.values))
            chi = (((q.xi.values-A@px)**2+(q.eta.values-A@py)**2)*W).sum()
            rec.update(mux=mx, muy=my, sig_mu=s, chi2_lin=chi, dof=2*len(q)-4, chi_zero=np.hypot(mx, my)/s, chi_host=np.hypot(*(np.array([mx, my])-PM))/np.hypot(s, 10))
        rows.append(rec)
R = pd.DataFrame(rows); R.to_csv(f'{F}/{T}_linked_motion.csv', index=False)
pd.set_option('display.width', 250)
print('objects:', len(R), ' by n_epochs:', R.nep.value_counts().to_dict(), ' gaia-matched:', R.gaia.sum())
R3 = R[(R.nep == 3)]
# precision vs mag (use H mag where available, else J)
for b in ['J', 'H', 'K']:
    bins = np.arange(13, 21, 0.5); x = R3.copy(); x['mb'] = pd.cut(x[b], bins)
    t = x.groupby('mb', observed=True).agg(n=('sig_mu', 'size'), med_sig_mu=('sig_mu', 'median'), rms_mux_bg=('mux', lambda v: 1.4826*np.median(np.abs(v-np.median(v)))), med_mux=('mux', 'median'), med_muy=('muy', 'median'))
    print(f'3-epoch precision vs {b}:'); print(t.round(1).to_string())
c = R[(R.nep >= 2) & (R.chi_zero > 3) & (R.chi_host < 3)]
print('\nco-moving-consistent, |mu|>3 sigma (all, incl. Gaia):'); print(c.sort_values('sep_host').round(2).to_string())
c3 = R3[(R3.chi_zero > 3) & (R3.chi_host < 3)]; print('\n3-epoch subset:', len(c3))
