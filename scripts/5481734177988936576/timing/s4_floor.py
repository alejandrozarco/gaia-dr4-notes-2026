"""prereg_addendum_1: injection-copy statistics -> timing and b error floors; floored observed db/dt. usage: s4_floor.py WORK"""
import os, sys, json, glob
import numpy as np
W = sys.argv[1]; out = []
def log(s=''): print(s, flush=True); out.append(s)
RJ = json.load(open(f'{W}/data/F00283.json')); P = RJ['real']['P']
files = sorted(glob.glob(f'{W}/out/inject/s1_inj_*.json'))
pool = {'short': [], 'long': []}; bpool = []; slopes = []
def line(y, v, e):
    X = np.c_[np.ones(len(y)), y - 2022]; w = 1 / e ** 2; Cv = np.linalg.inv(X.T @ (X * w[:, None])); p = Cv @ (X.T @ (w * v))
    c2 = float((((v - X @ p) / e) ** 2).sum()); nu = len(y) - 2; return p, Cv * max(1, c2 / nu), c2, nu
log('INJECTION COPIES (pre-whitened light curves, constant b 0.6754, zero TTV by construction)')
for f in files:
    d = json.load(open(f)); T = [x for x in d['tess'] if np.isfinite(x['err']) and not x['edge']]
    n = np.array([x['epoch'] for x in T]); t = np.array([x['tc'] for x in T]); e = np.array([x['err'] for x in T]); ex = np.array([x['exptime'] for x in T])
    w = 1 / e ** 2; X = np.c_[np.ones(len(n)), n - 30.]; c = np.linalg.lstsq(X * np.sqrt(w)[:, None], t * np.sqrt(w), rcond=None)[0]; r = t - X @ c
    for cl, m in (('short', ex <= 200), ('long', ex > 200)):
        pool[cl] += [(a, b) for a, b in zip(r[m], e[m])]
    S = d['sectors']; yy = np.array([v['year'] for v in S.values()]); bb = np.array([v['b'] for v in S.values()]); be = np.array([v['b_err'] for v in S.values()])
    ok = np.isfinite(be) & (be > 0); p, Cv, c2, nu = line(yy[ok], bb[ok], be[ok]); slopes.append(p[1])
    bpool += [(a - 0.6754, b) for a, b in zip(bb[ok], be[ok])]
    m1 = ex <= 200; m2 = ex > 200
    log(f'{os.path.basename(f)}: N {len(n)} | timing rms 120/200-s {r[m1].std() * 1440:5.1f} min (chi2/dof {((r[m1] / e[m1]) ** 2).sum() / max(1, m1.sum() - 1):5.1f}), '
        f'1800-s {r[m2].std() * 1440:5.1f} min (chi2/dof {((r[m2] / e[m2]) ** 2).sum() / max(1, m2.sum() - 1):5.1f}) | sector b: mean {bb[ok].mean():.4f} rms {bb[ok].std():.4f} '
        f'chi2/dof(const truth) {(((bb[ok] - 0.6754) / be[ok]) ** 2).sum() / ok.sum():.2f} | spurious db/dt {p[1]:+.4f} +- {np.sqrt(Cv[1, 1]):.4f} /yr')
FL = {}
for cl in ('short', 'long'):
    a = np.array(pool[cl]); r, e = a[:, 0], a[:, 1]
    c2 = ((r / e) ** 2).sum() / len(r)
    if c2 <= 1: fl = 0.0
    else:
        lo, hi = 0.0, 0.2
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            if ((r ** 2) / (e ** 2 + mid ** 2)).sum() / len(r) > 1: lo = mid
            else: hi = mid
        fl = 0.5 * (lo + hi)
    FL[cl] = fl
    log(f'pooled {cl}: n {len(r)} rms {r.std() * 1440:.1f} min, median adopted error {np.median(e) * 1440:.2f} min, chi2/dof {c2:.1f} -> floor {fl * 1440:.2f} min')
a = np.array(bpool); r, e = a[:, 0], a[:, 1]; c2 = ((r / e) ** 2).sum() / len(r)
lo, hi = 0.0, 0.2
for _ in range(60):
    mid = 0.5 * (lo + hi)
    if ((r ** 2) / (e ** 2 + mid ** 2)).sum() / len(r) > 1: lo = mid
    else: hi = mid
fb = 0.5 * (lo + hi) if c2 > 1 else 0.0
log(f'pooled sector b: n {len(r)} rms about truth {r.std():.4f} (mean offset {r.mean():+.4f}), median error {np.median(e):.4f}, chi2/dof {c2:.2f} -> b floor {fb:.4f}')
sl = np.array(slopes); log(f'spurious db/dt over {len(sl)} copies: mean {sl.mean():+.4f}, rms {sl.std():.4f}, max |.| {np.abs(sl).max():.4f} /yr')
# observed slopes with floor
bobs = {}
for lab, fn, short in (('T_P', 's1_times_P.json', False), ('T_O', 's1_times_O.json', False), ('T_P120', 's1_times_P.json', True)):
    S = json.load(open(f'{W}/out/{fn}'))['sectors']
    yy = np.array([v['year'] for v in S.values()]); bb = np.array([v['b'] for v in S.values()]); be = np.array([v['b_err'] for v in S.values()]); ex = np.array([v['exptime'] for v in S.values()])
    ok = np.isfinite(be) & (be > 0) & ((ex <= 200) if short else True)
    p, Cv, c2, nu = line(yy[ok], bb[ok], np.hypot(be[ok], fb)); se = np.sqrt(Cv[1, 1])
    bobs[lab] = [float(p[1]), float(se)]
    distinct = abs(p[1]) > 3 * sl.std() and abs(p[1]) > 3 * se
    log(f'observed db/dt {lab} with b floor: {p[1]:+.4f} +- {se:.4f} /yr (chi2 {c2:.1f}/{nu}); |slope|/rms(injected) {abs(p[1]) / sl.std():.1f}, /err {abs(p[1]) / se:.1f} -> distinct from injected noise: {distinct}')
bobs['T_P+G'] = bobs['T_P']
FL['bobs'] = bobs; FL['bfloor'] = fb
json.dump(FL, open(f'{W}/out/inject/floors.json', 'w'), indent=1)
open(f'{W}/out/inject/floors.txt', 'w').write('\n'.join(out) + '\n')
