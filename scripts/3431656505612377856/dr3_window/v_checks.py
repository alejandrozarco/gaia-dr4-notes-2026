"""validate.py: machinery checks before the simulation (deviations_log E8, E6).
V1: subtract the catalogue orbit (central values, bare_deep orbit.py photocentre) from all used DR4 CCD abscissae and fit 5 parameters;
    must give the DR4 catalogue parallax / pm within 1 catalogue sigma. Weights 1/(sigma^2 + 0.760^2) (DPAC jitter); variants:
    note 7's jitter 2.25 mas, and per-transit means with equal weights (the simulation's weighting).
V2: 5-parameter fit without orbit (weights 1/sigma^2, as note 7's orbit_refit.py): parallax near 7.7 mas.
V3: run C's parallax factors (t4_dr3sim.py formula, astropy built-in ephemeris) at the real transit times and scan angles against the
    file's parallax_factor_al.
Writes out/validation.txt."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from astropy.utils import iers
iers.conf.auto_download = False
from astropy.time import Time
from astropy.coordinates import get_body_barycentric
import sim, epoch
o, g, d3, d2 = sim.rows()
tab, ccd, tr = epoch.load(sim.SRC + '/EPOCH_ASTROMETRY_DR4_3431656505612377856.xml')
L = []
def P(s): print(s, flush=True); L.append(s)
u = ccd['used']
jd, th, fal, w, sw, tyr, tid = ccd['jd_bary'][u], ccd['th'][u], ccd['fal'][u], ccd['w'][u], ccd['sw'][u], ccd['t_yr'][u], ccd['tid'][u]
s, c = np.sin(np.radians(th)), np.cos(np.radians(th))
P(f'used CCD observations {len(w)} in {len(set(tid))} transits; jd_bary {jd.min():.3f}-{jd.max():.3f}')
cen = dict(a0=np.array([o.semi_major_axis]), plx=np.array([o.parallax]), P=np.array([o.period]), e=np.array([o.eccentricity]),
           inc=np.radians([o.inclination]), om=np.radians([o.arg_periastron]), Om=np.radians([o.pos_ascending_node]), Tp=np.array([o.t_periastron]))
A, B, Fc, G = sim.orbit.thiele_innes(cen)
P(f'catalogue Thiele-Innes from Campbell (orbit.py): A {A[0]:.3f} B {B[0]:.3f} F {Fc[0]:.3f} G {G[0]:.3f} mas '
  f'(note 7 refit: -11.882, -9.037, 11.400, 1.775 at its own T0 -377.1 d)')
orb_al = sim.al_signal(jd, s, c, cen)[0]
A5 = np.c_[s, c, fal, s * tyr, c * tyr]   # tyr: years from J2017.5 (barycentric), as note 7
cat = np.array([g.parallax, g.pmra, g.pmdec]); cerr = np.array([g.parallax_error, g.pmra_error, g.pmdec_error])
def wfit(A_, y, wt):
    N = A_.T @ (A_ * wt[:, None]); cov = np.linalg.inv(N); p = cov @ (A_.T @ (wt * y)); r = y - A_ @ p
    return p, np.sqrt(np.diag(cov)), float(np.sum(wt * r ** 2))
res = {}
for lab, jit in (('V1 jitter 0.760 (DPAC)', float(o.astrometric_jitter)), ('V1 variant jitter 2.25 (note 7)', 2.25), ('V1 variant jitter 0', 0.0)):
    p, e, chi = wfit(A5, w - orb_al, 1 / (sw ** 2 + jit ** 2))
    dz = (p[2:5] - cat) / cerr
    res[lab] = dz
    P(f'{lab}: plx {p[2]:.3f} +- {e[2]:.3f}, pmra {p[3]:.3f} +- {e[3]:.3f}, pmdec {p[4]:.3f} +- {e[4]:.3f}; chi2 {chi:.0f} ({len(w)} obs); '
      f'minus catalogue in catalogue sigmas: {dz[0]:+.2f}, {dz[1]:+.2f}, {dz[2]:+.2f}')
# per-transit means, equal weights (the simulation's weighting), J2016.0
trd = tr[tr.n_used > 0].reset_index(drop=True)
cen_tr = sim.al_signal(trd.jd_bary.values, np.sin(np.radians(trd.th.values)), np.cos(np.radians(trd.th.values)), cen)[0]
M, s_t, c_t = sim.design5(trd.jd_bary.values, trd.th.values, trd.fal.values)
p, r, aen = sim.fit5(M, trd.w_used.values - cen_tr)
dzt = (np.array([p[4], p[2], p[3]]) - cat) / cerr
P(f'V1 variant per-transit means, equal weights ({len(trd)} transits): plx {p[4]:.3f}, pmra {p[2]:.3f}, pmdec {p[3]:.3f}; minus catalogue in '
  f'catalogue sigmas: {dzt[0]:+.2f}, {dzt[1]:+.2f}, {dzt[2]:+.2f}; rms residual {aen:.2f} mas')
# a deliberately wrong convention, to show the check can fail: orbit with the opposite sign
p_bad, e_bad, chi_bad = wfit(A5, w + orb_al, 1 / (sw ** 2 + float(o.astrometric_jitter) ** 2))
P(f'V1 control (orbit added with the wrong sign): plx {p_bad[2]:.3f}, pm ({p_bad[3]:.3f}, {p_bad[4]:.3f}), chi2 {chi_bad:.0f}')
v1 = all(abs(x) <= 1 for x in res['V1 jitter 0.760 (DPAC)'])
P(f'V1 PASS (all three within 1 catalogue sigma, DPAC jitter weights): {v1}')
# V2
p, e, chi = wfit(A5, w, 1 / sw ** 2)
P(f'V2 5-parameter only, weights 1/sigma^2: plx {p[2]:.3f} +- {e[2]:.3f}, pm ({p[3]:.2f}, {p[4]:.2f}), chi2 {chi:.0f} for {len(w) - 5} dof (note 7: 7.725, (90.94, -99.05), 2985)')
M, _, _ = sim.design5(trd.jd_bary.values, trd.th.values, trd.fal.values)
p2, r2, aen2 = sim.fit5(M, trd.w_used.values)
P(f'V2 variant per-transit means, equal weights: plx {p2[4]:.3f}, pm ({p2[2]:.2f}, {p2[3]:.2f}); rms residual {aen2:.2f} mas')
# V3: run C's parallax factors
ra, dec = np.radians(g.ra), np.radians(g.dec)
jo = trd.jd_obs.values
x, y, z = get_body_barycentric('earth', Time(jo, format='jd', scale='tcb')).xyz.to_value('AU')
pia = x * np.sin(ra) - y * np.cos(ra); pid = x * np.cos(ra) * np.sin(dec) + y * np.sin(ra) * np.sin(dec) - z * np.cos(dec)
fC = np.sin(np.radians(trd.th.values)) * pia + np.cos(np.radians(trd.th.values)) * pid
dfa = fC - trd.fal.values; k = np.sum(fC * trd.fal.values) / np.sum(fC ** 2)
P(f'V3 parallax factor (t4_dr3sim formula, Earth) minus file parallax_factor_al over {len(trd)} transits: rms {np.sqrt(np.mean(dfa ** 2)):.4f}, '
  f'max |diff| {np.max(np.abs(dfa)):.4f}; best scale file/formula {k:.4f} (Gaia at L2 is ~1 % farther than the Earth)')
open(sim.OUT + '/validation.txt', 'w').write('\n'.join(L) + '\n')
