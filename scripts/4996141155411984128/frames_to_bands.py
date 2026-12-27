"""frames_to_bands.py DATA_FOLDER : averages the per-frame positions (file 14) per night and band as the two reductions did, and compares with file 11.
Reduction 3: mean of the frames within 4 median deviations (+1 mas) in east and north. Reduction 4: per setting the mean of the frames within 3.5
robust sigma of the median in separation and angle, then the mean of the three settings."""
import sys, csv, numpy as np
D = sys.argv[1]
rows = lambda f: list(csv.DictReader((l for l in open(D + f) if l[0] != '#')))
F, B = (rows('/14_positions_by_frame.csv'), rows('/11_positions_by_band.csv'))
mad = lambda x: 1.4826 * np.median(abs(x - np.median(x)))
W = []
for r in B:
    q = [f for f in F if f['reduction'] == r['reduction'] and f['band'] == r['band'] and (abs(float(f['mjd']) - float(r['mjd'])) < 0.4)]
    if not q:
        continue
    if r['reduction'] == '3':
        s, p = np.array([[float(f['sep_mas']), np.radians(float(f['pa_deg']))] for f in q]).T
        E, N = (s * np.sin(p), s * np.cos(p))
        k = (abs(E - np.median(E)) < 4 * mad(E) + 1) & (abs(N - np.median(N)) < 4 * mad(N) + 1)
        a = (np.hypot(E[k].mean(), N[k].mean()), np.degrees(np.arctan2(E[k].mean(), N[k].mean())) % 360)
        n = k.sum()
    else:
        o = []
        for v in ('setting 1', 'setting 2', 'setting 3'):
            z = np.array([[float(f['sep_mas']), float(f['pa_deg'])] for f in q if f['fit'] == v])
            m = np.median(z, 0)
            s = 1.4826 * np.median(abs(z - m), 0) + 0.001
            k = (abs(z - m) < 3.5 * s).all(1)
            o.append(z[k].mean(0))
            n = k.sum()
        a = np.mean(o, 0)
    d = (a[0] - float(r['sep_mas']), a[1] - float(r['pa_deg']))
    W.append(d)
    print('reduction', r['reduction'], r['mjd'], r['band'], '%.2f %.2f' % tuple(a), 'frames', n, 'minus file 11: %+.3f mas %+.3f deg' % d)
print('largest difference: %.3f mas, %.3f deg in %d means' % (*np.abs(W).max(0), len(W)))
