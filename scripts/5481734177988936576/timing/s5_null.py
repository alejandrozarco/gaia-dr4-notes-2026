"""prereg_addendum_2 extra: chi2_min over inner orientations for null outer orbits vs the DR4 orbit (T_P and T_O, floored errors).
usage: s5_null.py WORK nominal.npz null1.npz ..."""
import sys, json, os
import numpy as np
W = sys.argv[1]; fl = json.load(open(f'{W}/out/inject/floors.json')); out = []
for ver in ('P', 'O'):
    S = json.load(open(f'{W}/out/s1_times_{ver}.json'))['tess']
    T = [x for x in S if np.isfinite(x['err']) and not x['edge']]
    n = np.array([x['epoch'] for x in T]); t = np.array([x['tc'] for x in T])
    e = np.array([np.hypot(x['err'], fl['short'] if x['exptime'] <= 200 else fl['long']) for x in T])
    X0 = np.c_[np.ones(len(n)), n - 30.]; w = 1 / e ** 2; A = X0 * np.sqrt(w)[:, None]; pinv = np.linalg.pinv(A)
    def chimin(f):
        z = np.load(f); M = z['d0_T'][:, n - z['d0_eps'][0]]; Y = (t[None, :] - M) * np.sqrt(w)[None, :]
        r = Y - (Y @ pinv.T) @ A.T; c = (r ** 2).sum(1); c[~np.all(np.isfinite(M), 1)] = np.inf
        return c.min(), z['d0_el']
    c0 = np.sum(((t - X0 @ np.linalg.lstsq(A, t * np.sqrt(w), rcond=None)[0]) / e) ** 2)
    out.append(f'T_{ver} (floored errors): no-signal chi2 {c0:.1f}')
    for f in sys.argv[2:]:
        c, el = chimin(f)
        out.append(f'  {os.path.basename(f):18s} P {el[0]:7.2f} tp {el[5]:7.2f} i {el[4]:6.2f} -> chi2_min over 360 orientations {c:7.1f}')
print('\n'.join(out)); open(f'{W}/out/null_orbits.txt', 'w').write('EXTRA (prereg_addendum_2), not part of the verdict\n' + '\n'.join(out) + '\n')
