"""decode_corr.py (deviations_log E2): order of the seven orbital parameters in the DR4 correlation vector of note 7's orbit row.
Builds the correlation matrix of the Campbell model (ra*, dec, parallax, pmra, pmdec, P, Tp, e, i, omega, Omega, a0) fitted to the
used DR4 CCD abscissae (Jacobian at the catalogue values, bare_deep orbit.py photocentre, weights 1/(sigma^2 + 0.760^2)), and
compares it with the catalogue matrix for all 5040 orders of the seven orbital slots (catalogue slots 5..11).
Acceptance as fixed in E2. Writes out/decode_corr.txt and out/corr_decoded_order.txt."""
import sys, os, itertools; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import sim, epoch
o, g, d3, d2 = sim.rows()
tab, ccd, tr = epoch.load(sim.SRC + '/EPOCH_ASTROMETRY_DR4_3431656505612377856.xml')
L = []
def P(s): print(s, flush=True); L.append(s)
u = ccd['used']
jd, th, fal, sw, tyr = ccd['jd_bary'][u], ccd['th'][u], ccd['fal'][u], ccd['sw'][u], ccd['t_yr'][u]
s, c = np.sin(np.radians(th)), np.cos(np.radians(th))
NAMES = ['P', 'Tp', 'e', 'inc', 'omega', 'Omega', 'a0']
x0 = np.array([o.period, o.t_periastron, o.eccentricity, o.inclination, o.arg_periastron, o.pos_ascending_node, o.semi_major_axis], float)
def orb(x):
    d = dict(P=np.array([x[0]]), Tp=np.array([x[1]]), e=np.array([x[2]]), inc=np.radians([x[3]]), om=np.radians([x[4]]),
             Om=np.radians([x[5]]), a0=np.array([x[6]]), plx=np.array([1.0]))
    return sim.al_signal(jd, s, c, d)[0]
h = np.array([0.05, 0.05, 1e-4, 1e-3, 1e-3, 1e-3, 1e-4])
J = [s, c, fal, s * tyr, c * tyr]
for k in range(7):
    xp, xm = x0.copy(), x0.copy(); xp[k] += h[k]; xm[k] -= h[k]
    J.append((orb(xp) - orb(xm)) / (2 * h[k]))
J = np.column_stack(J)
W = 1 / (sw ** 2 + float(o.astrometric_jitter) ** 2)
cov = np.linalg.inv(J.T @ (J * W[:, None])); e_ = np.sqrt(np.diag(cov)); Cm = cov / np.outer(e_, e_)
Cc = sim.corr_matrix(o.correlations)
P('model errors at the catalogue values (DPAC jitter weights) vs catalogue errors:')
cat_err = [o.ra_error, o.dec_error, o.parallax_error, o.pmra_error, o.pmdec_error] + [o[k + '_error'] for k in sim.ORB]
for nm, a, b in zip(['ra*', 'dec', 'plx', 'pmra', 'pmdec'] + NAMES, e_, cat_err):
    P(f'  {nm:6s} model {a:.4g}   catalogue {b:.4g}')
P('check: astrometric 5x5 block, model vs catalogue (max |diff|) %.3f' % np.max(np.abs(Cm[:5, :5] - Cc[:5, :5])))
mask = np.zeros((12, 12), bool)
for i in range(12):
    for j in range(i + 1, 12):
        if j >= 5: mask[i, j] = True   # 56 entries involving an orbital slot
assert mask.sum() == 56
res = []
for perm in itertools.permutations(range(7)):
    idx = list(range(5)) + [5 + p for p in perm]   # catalogue slot 5+k holds model parameter perm[k]
    Cp = Cm[np.ix_(idx, idx)]
    d = (Cp - Cc)[mask]; da = (np.abs(Cp) - np.abs(Cc))[mask]
    res.append((float(np.sqrt(np.mean(d ** 2))), float(np.sqrt(np.mean(da ** 2))), perm))
res.sort(key=lambda r: r[0])
P('best orders (catalogue slots 5..11 -> parameter), signed rms / |r| rms:')
for r_ in res[:8]:
    P(f'  {r_[0]:.4f} / {r_[1]:.4f}  ' + ', '.join(NAMES[p] for p in r_[2]))
ra = sorted(res, key=lambda r: r[1])
P('best by |r| rms: ' + f'{ra[0][1]:.4f} ' + ', '.join(NAMES[p] for p in ra[0][2]) + f'; second {ra[1][1]:.4f} ' + ', '.join(NAMES[p] for p in ra[1][2]))
best, second = res[0], res[1]
diffpos = [k for k in range(7) if best[2][k] != second[2][k]]
swap_ok = False
if len(diffpos) == 2:
    a, b = best[2][diffpos[0]], best[2][diffpos[1]]
    swap_ok = abs(Cm[5 + a, 5 + b]) >= 0.98
acc = best[0] <= 0.15 and (second[0] >= 1.5 * best[0] or swap_ok)
P(f'acceptance (E2): best rms {best[0]:.4f} <= 0.15: {best[0] <= 0.15}; second {second[0]:.4f} >= 1.5 x best: {second[0] >= 1.5 * best[0]}; '
  f'second differs only by a swap of a |r|>=0.98 pair: {swap_ok}; ACCEPTED: {acc}')
# the decoded matrix in ORB order (sim.ORB = period, t_periastron, eccentricity, inclination, arg_periastron, pos_ascending_node, semi_major_axis)
order = best[2]   # slot k -> param order[k]
inv = {p: k for k, p in enumerate(order)}
C7 = np.array([[Cc[5 + inv[i], 5 + inv[j]] for j in range(7)] for i in range(7)])
P('decoded catalogue correlation block (rows/cols P, Tp, e, inc, omega, Omega, a0):')
for i in range(7):
    P('  ' + ' '.join(f'{C7[i, j]:+.3f}' for j in range(7)))
P('model correlation block, same order:')
for i in range(7):
    P('  ' + ' '.join(f'{Cm[5 + i, 5 + j]:+.3f}' for j in range(7)))
P('eigenvalues of the decoded block (must be > 0): ' + ', '.join(f'{v:.2e}' for v in np.linalg.eigvalsh(C7)))
open(sim.OUT + '/decode_corr.txt', 'w').write('\n'.join(L) + '\n')
np.savetxt(sim.OUT + '/corr_decoded_C7.txt', C7, header='decoded 7x7 correlation, order ' + ' '.join(sim.ORB) + f'; accepted {acc}')
open(sim.OUT + '/corr_decoded_order.txt', 'w').write(('ACCEPTED' if acc else 'REJECTED') + ' slots 5..11 = ' + ', '.join(NAMES[p] for p in order) + '\n')
