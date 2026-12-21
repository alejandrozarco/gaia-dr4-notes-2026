# Own check of the order of the seven orbital parameters in the 66-element correlation vector.
# Method: Jacobian of the 12-parameter model (5p + Campbell orbit, classical TI, Tp rel. J2017.5) at the catalogue values,
# all used CCD observations, weights 1/(sigma^2 + jitter^2); covariance -> correlation; compare with the catalogue matrix
# over all 5040 orders of the orbital slots 5..11. Also reports the DR4 column order and a few named orders.
import sys, os, math, itertools, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from vdata import load, JD2017_5
from vcore import wlsq, five_p_row, ti_from_campbell, photocentre, along_scan, solve_spd, D2R
from vcat import orbit_row, corr_matrix

o = orbit_row()
ccd, trs = load()
JIT = o['jitter']
w8 = [1.0 / (c['s'] ** 2 + JIT ** 2) for c in ccd]
names = ['P', 'Tp', 'e', 'inc', 'omega', 'Omega', 'a0']
p0 = dict(P=o['P'], Tp=o['Tp'], e=o['e'], inc=o['inc'], omega=o['omega'], Omega=o['Omega'], a0=o['a0'])
step = dict(P=0.05, Tp=0.2, e=1e-4, inc=0.01, omega=0.05, Omega=0.01, a0=0.01)


def orbit_al(p, c):
    A, B, F, G = ti_from_campbell(p['a0'], p['inc'], p['omega'], p['Omega'])
    el = dict(P=p['P'], e=p['e'], Tp_abs=JD2017_5 + p['Tp'], A=A, B=B, F=F, G=G)
    da, dd = photocentre(c['t'], el, 'classical')
    return along_scan(da, dd, c['psi'])


J = []
for c in ccd:
    r5 = five_p_row(c['t'], c['psi'], c['pf'], JD2017_5)
    row = [r5[0], r5[1], r5[4], r5[2], r5[3]]  # catalogue order: ra, dec, parallax, pmra, pmdec
    for n in names:
        pp = dict(p0); pm_ = dict(p0)
        pp[n] += step[n]; pm_[n] -= step[n]
        row.append((orbit_al(pp, c) - orbit_al(pm_, c)) / (2 * step[n]))
    J.append(row)
npar = 12
Nm = [[sum(w * r[i] * r[j] for r, w in zip(J, w8)) for j in range(npar)] for i in range(npar)]
_, cov = solve_spd(Nm, [0.0] * npar)
err = [math.sqrt(cov[i][i]) for i in range(npar)]
R = [[cov[i][j] / (err[i] * err[j]) for j in range(npar)] for i in range(npar)]
lab = ['ra', 'dec', 'plx', 'pmra', 'pmdec'] + names
print('formal errors from the Jacobian (catalogue errors in brackets):')
caterr = [None, None, o['parallax_error'], o['pmra_error'], o['pmdec_error'], o['P_error'], o['Tp_error'], o['e_error'],
          o['inc_error'], o['omega_error'], o['Omega_error'], o['a0_error']]
for l, e_, ce in zip(lab, err, caterr):
    print('  %-6s %.4g (%s)' % (l, e_, ce))
C = corr_matrix(o['corr'], 12)
print('astrometric block check (catalogue vs Jacobian):')
for i in range(5):
    print('  ' + ' '.join('%+.3f/%+.3f' % (C[i][j], R[i][j]) for j in range(5)))

res = []
for perm in itertools.permutations(range(7)):
    # perm[k] = index (in names) of the parameter that sits in catalogue slot 5+k
    idx = list(range(5)) + [5 + p for p in perm]
    d2 = 0.0; n = 0
    for i in range(12):
        for j in range(i + 1, 12):
            if i >= 5 or j >= 5:
                d2 += (C[i][j] - R[idx[i]][idx[j]]) ** 2; n += 1
    res.append((math.sqrt(d2 / n), perm))
res.sort()
print('best orders (catalogue slots 5..11), rms over the 56 entries with an orbital parameter:')
for r_, perm in res[:6]:
    print('  %.4f  %s' % (r_, ', '.join(names[p] for p in perm)))
colorder = tuple(range(7))
for r_, perm in res:
    if perm == colorder:
        print('  DR4 column order (P, Tp, e, inc, omega, Omega, a0): rms %.4f, rank %d of 5040' % (r_, res.index((r_, perm)) + 1))
agent = tuple(names.index(n) for n in ['a0', 'omega', 'Omega', 'inc', 'e', 'P', 'Tp'])
for k, (r_, perm) in enumerate(res):
    if perm == agent:
        print('  test agent order (a0, omega, Omega, inc, e, P, Tp): rms %.4f, rank %d' % (r_, k + 1))
best = res[0][1]
print('catalogue 7x7 orbital block in decoded order', [names[p] for p in best])
for i in range(7):
    print('  ' + ' '.join('%+.3f' % C[5 + i][5 + j] for j in range(7)) + '   | Jacobian: ' +
          ' '.join('%+.3f' % R[5 + best[i]][5 + best[j]] for j in range(7)))
json.dump(dict(best_order=[names[p] for p in best], rms=res[0][0], second=[names[p] for p in res[1][1]],
               rms2=res[1][0]), open(os.path.join(os.path.dirname(__file__), '..', 'out', 'vcorr.json'), 'w'), indent=1)
