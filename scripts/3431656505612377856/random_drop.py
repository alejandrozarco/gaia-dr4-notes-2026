"""random_drop.py <votable> <out_txt> <n_draws>: null distribution for the 2016 drop. Removes 6 random transits (as many as 2016
has) N times and refits with fold_test.py's fit(); reports where the 2016 result (M2 median 1.17 for M1 0.65) falls."""
import sys, os, numpy as np
src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'fold_test.py')).read().split('rows = []')[0]
out, N = sys.argv[2], int(sys.argv[3]); sys.argv = [sys.argv[0], sys.argv[1], '/dev/null']
exec(compile(src, 'fold_test_functions', 'exec'))
rng = np.random.default_rng(2016); trs = np.array(sorted(set(TID))); res = []
with open(out, 'w') as fh:
    for k in range(N):
        drop = rng.choice(trs, 6, replace=False); o = fit(~np.isin(TID, drop), label='rand %d' % k)
        res.append((o['M2_0.65'][1], o['plx'], o['P'])); fh.write('%d %.3f %.3f %.1f %s\n' % (k, *res[-1], ' '.join(map(str, drop)))); fh.flush()
    m = np.array([r[0] for r in res])
    fh.write('SUMMARY n %d: M2 median over draws %.2f, 5-95 %% %.2f-%.2f, min %.2f; fraction <= 1.17: %.3f\n' % (N, np.median(m), *np.percentile(m, [5, 95]), m.min(), np.mean(m <= 1.17)))
