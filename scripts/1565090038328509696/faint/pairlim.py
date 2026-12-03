"""Mass limit for the motion search: object must be detected (5 sigma) in two epochs. Uses ATMO2020 CEQ colours at each mass. usage: pairlim.py F tag plx"""
import sys, glob, numpy as np, pandas as pd
F, T, plx = sys.argv[1], sys.argv[2], float(sys.argv[3]); dm = 5*np.log10(1000/plx)-5
D = 'work/review/dl'
tr = {}
for f in glob.glob(D + '/atmo/x/evolutionary_tracks/ATMO_CEQ/MKO_WISE_IRAC/*_ATMO_CEQ_vega.txt'):
    a = np.loadtxt(f, comments='#'); tr[a[0, 0]] = a
ms = np.array(sorted(tr)); L = pd.read_csv(f'{F}/{T}_limits_5sigma.csv')
pairs = [('J15', 'H23'), ('J15', 'K19'), ('K19', 'H23')] + ([('J15', 'J17')] if 'withJ17' in sys.argv else [])
rows = []
for ann, q in L.groupby('ann', sort=False):
    lim = dict(zip(q.band, q.lim_med)); rec = dict(ann=ann, **{f'{k}_5sig': v for k, v in lim.items()})
    for age in (0.3, 0.414, 0.5):
        A = np.array([[np.interp(np.log10(age), np.log10(tr[m][:, 1]), tr[m][:, j]) for j in (2, 7, 8, 9)] for m in ms])
        app = dict(J=A[:, 1]+dm, H=A[:, 2]+dm, K=A[:, 3]+dm)
        best = (np.inf, None)
        for p in pairs:
            if not all(b in lim for b in p): continue
            det = np.all([app[b[0]] < lim[b] for b in p], axis=0)
            # smallest mass above which all masses are detected
            nd = np.where(~det)[0]; mmin = ms[nd.max()+1] if len(nd) and nd.max()+1 < len(ms) else (ms[0] if not len(nd) else np.inf)
            if mmin < best[0]: best = (mmin, p)
        rec[f'M_{age}Gyr_MJup'] = round(best[0]*1047.6, 1); rec[f'pair_{age}'] = '+'.join(best[1]) if best[1] else ''
        if age == 0.414:
            k = np.argmin(abs(ms-best[0])); rec['Teff_414'] = round(A[k, 0]); rec['MJ,MH,MK_414'] = f'{A[k,1]:.1f},{A[k,2]:.1f},{A[k,3]:.1f}'
    rows.append(rec)
O = pd.DataFrame(rows); pd.set_option('display.width', 250); print(O.to_string(index=False)); O.to_csv(f'{F}/{T}_motion_search_mass_limits{"_withJ17" if "withJ17" in sys.argv else ""}.csv', index=False)
