"""main_sim.py: the rule's primary simulation (DR3 window, the star's own DR4 transits) and secondary runs C (random DR3-like
sampling, as bare_deep t4_dr3sim.py) and D (DR2 window against the DR2 row); sensitivity: independent orbit draws; extra (E9): the
5-parameter fit of the real DR4 abscissae in the DR3 window. Writes out/sim_*.csv, out/sim_results.txt, out/sim_results.json."""
import sys, os, json; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
from astropy.utils import iers
iers.conf.auto_download = False
from astropy.time import Time
from astropy.coordinates import get_body_barycentric
import sim, epoch
o, g, d3, d2 = sim.rows()
tab, ccd, tr = epoch.load(sim.SRC + '/EPOCH_ASTROMETRY_DR4_3431656505612377856.xml')
L = []
def P(s): print(s, flush=True); L.append(s)
NDRAW = 400; BIAS = float(g.tentative_parallax_bias)
C7 = np.loadtxt(sim.OUT + '/corr_decoded_C7.txt')
assert open(sim.OUT + '/corr_decoded_order.txt').read().startswith('ACCEPTED')
dC = sim.draws(o, BIAS, NDRAW, np.random.default_rng(20261221), C7)          # primary: decoded correlations
dI = sim.draws(o, BIAS, NDRAW, np.random.default_rng(20261221), None)        # sensitivity: independent (orbit.draws)
P(f'orbit draws: correlated {len(dC["a0"])} kept of {NDRAW}, e clipped at 0 in {int(np.sum(dC["e"] == 0))}; independent {len(dI["a0"])} kept, e clipped {int(np.sum(dI["e"] == 0))}')
P(f'parallax bias subtracted from drawn parallax: {BIAS:.4f} mas (no effect on the along-scan displacement)')
dr4 = np.array([g.parallax, g.pmra, g.pmdec]); e4 = np.array([g.parallax_error, g.pmra_error, g.pmdec_error])
v3 = np.array([d3.parallax, d3.pmra, d3.pmdec]); e3 = np.array([d3.parallax_error, d3.pmra_error, d3.pmdec_error])
v2 = np.array([d2.parallax, d2.pmra, d2.pmdec]); e2 = np.array([d2.parallax_error, d2.pmra_error, d2.pmdec_error])
P(f'DR4 (gaia_source, orbit solution): plx {dr4[0]:.3f} +- {e4[0]:.3f}, pmra {dr4[1]:.3f} +- {e4[1]:.3f}, pmdec {dr4[2]:.3f} +- {e4[2]:.3f}')
P(f'DR3 (queried): plx {v3[0]:.3f} +- {e3[0]:.4f}, pmra {v3[1]:.3f} +- {e3[1]:.4f}, pmdec {v3[2]:.3f} +- {e3[2]:.4f}; AEN {d3.astrometric_excess_noise:.3f} '
  f'(sig {d3.astrometric_excess_noise_sig}); RUWE {d3.ruwe:.3f}; n_good_obs_al {d3.astrometric_n_good_obs_al}; matched transits {d3.astrometric_matched_transits}; params {d3.astrometric_params_solved}')
P(f'DR2 (queried): plx {v2[0]:.3f} +- {e2[0]:.4f}, pmra {v2[1]:.3f} +- {e2[1]:.4f}, pmdec {v2[2]:.3f} +- {e2[2]:.4f}; AEN {d2.astrometric_excess_noise:.3f}; '
  f'n_good_obs_al {d2.astrometric_n_good_obs_al}; params {d2.astrometric_params_solved}')
trd = tr[tr.n_used > 0].reset_index(drop=True)
def window(win):
    m = (trd.jd_obs >= win[0]) & (trd.jd_obs <= win[1]); return trd[m].sort_values('jd_obs').reset_index(drop=True)
def describe(w, lab):
    th = w.th.values % 180.0; ths = np.sort(th); gaps = np.diff(np.r_[ths, ths[0] + 180])
    R2 = np.abs(np.mean(np.exp(2j * np.radians(w.th.values))))
    hist = np.histogram(th, bins=np.arange(0, 181, 30))[0]
    yrs = 2010.0 + (w.jd_obs.values - epoch.JD2010) / 365.25
    P(f'{lab} sampling: {len(w)} transits, {int(w.n_used.sum())} used CCD observations; first {yrs.min():.3f}, last {yrs.max():.3f}, span {w.jd_obs.max() - w.jd_obs.min():.1f} d; '
      f'distinct visits (>1 d apart) {int(1 + np.sum(np.diff(np.sort(w.jd_obs.values)) > 1))}')
    P(f'   scan angle mod 180 (deg): {", ".join(f"{x:.0f}" for x in ths)}; per 30-deg bin {hist.tolist()}; largest gap {gaps.max():.0f} deg; '
      f'mean resultant length of 2*theta {R2:.2f} (0 = even, 1 = one direction)')
    P(f'   parallax factor AL range {w.fal.min():.3f} to {w.fal.max():.3f}')
w3 = window(sim.DR3WIN); w2 = window(sim.DR2WIN)
describe(w3, 'DR3 window (primary)'); describe(w2, 'DR2 window (run D)')
w3.to_csv(sim.OUT + '/sampling_dr3_window.csv', index=False); w2.to_csv(sim.OUT + '/sampling_dr2_window.csv', index=False)
results = {}
def run(lab, w, d, obs, sig, aen_obs, fname):
    pred = sim.predict(w.jd_bary.values, w.th.values, w.fal.values, d)
    pd.DataFrame(pred, columns=['d_parallax', 'd_pmra', 'd_pmdec', 'aen_proxy']).to_csv(sim.OUT + '/' + fname, index=False)
    r = sim.summarize(pred, obs, sig, aen_obs); results[lab] = r; P(sim.fmt(r, lab)); return r
obs3 = v3 - dr4; sig3 = np.sqrt(e3 ** 2 + e4 ** 2)
P(''); P('=== PRIMARY (rule): DR3 window, own transits, catalogue orbit, decoded correlations')
run('primary', w3, dC, obs3, sig3, float(d3.astrometric_excess_noise), 'sim_primary_draws.csv')
P(''); P('=== sensitivity: primary with independent orbit draws (orbit.py draws)')
run('primary_independent_draws', w3, dI, obs3, sig3, float(d3.astrometric_excess_noise), 'sim_primary_indep_draws.csv')
# run C: random DR3-like sampling, a fresh sampling per orbit draw (t4_dr3sim.py)
P(''); P('=== secondary C: random DR3-like sampling (t4_dr3sim.py scheme)')
ntr = int(round(float(d3.astrometric_n_good_obs_al) / 9.0)); rngS = np.random.default_rng(20261223)
ra, dec = np.radians(g.ra), np.radians(g.dec); T0, T1 = sim.DR3WIN
predC = np.empty((len(dC['a0']), 4))
for k in range(len(dC['a0'])):
    t = np.sort(rngS.uniform(T0, T1, ntr)); psi = rngS.uniform(0, 2 * np.pi, ntr)
    x, y, z = get_body_barycentric('earth', Time(t, format='jd', scale='tcb')).xyz.to_value('AU')
    pia = x * np.sin(ra) - y * np.cos(ra); pid = x * np.cos(ra) * np.sin(dec) + y * np.sin(ra) * np.sin(dec) - z * np.cos(dec)
    th = np.degrees(psi); fal = np.sin(psi) * pia + np.cos(psi) * pid
    dd = {kk: v[k:k + 1] for kk, v in dC.items()}
    predC[k] = sim.predict(t, th, fal, dd)[0]
pd.DataFrame(predC, columns=['d_parallax', 'd_pmra', 'd_pmdec', 'aen_proxy']).to_csv(sim.OUT + '/sim_C_draws.csv', index=False)
P(f'C: N = round({d3.astrometric_n_good_obs_al}/9) = {ntr} transits per sampling, {len(predC)} samplings (one per orbit draw)')
rC = sim.summarize(predC, obs3, sig3, float(d3.astrometric_excess_noise)); results['C_random_sampling'] = rC; P(sim.fmt(rC, 'C_random_sampling'))
# run D: DR2 window against the DR2 row
P(''); P('=== secondary D: DR2 window, own transits, against the DR2 row')
obs2 = v2 - dr4; sig2 = np.sqrt(e2 ** 2 + e4 ** 2)
run('D_dr2_window', w2, dC, obs2, sig2, float(d2.astrometric_excess_noise), 'sim_D_draws.csv')
# extra E9: the real DR4 abscissae in the DR3 window, 5-parameter fit
P(''); P('=== extra (E9, not in the rule, no threshold): 5-parameter fit of the real DR4 abscissae of the DR3-window transits')
M, s_, c_ = sim.design5(w3.jd_bary.values, w3.th.values, w3.fal.values)
p, r, aen = sim.fit5(M, w3.w_used.values)
P(f'per-transit means, equal weights ({len(w3)} transits): plx {p[4]:.3f}, pmra {p[2]:.3f}, pmdec {p[3]:.3f}; rms residual (AEN-proxy style) {aen:.2f} mas')
P(f'   minus DR3 published: plx {p[4] - v3[0]:+.3f}, pmra {p[2] - v3[1]:+.3f}, pmdec {p[3] - v3[2]:+.3f} (DR3 sigmas {e3[0]:.2f}, {e3[1]:.2f}, {e3[2]:.2f})')
P(f'   minus DR4 catalogue: plx {p[4] - dr4[0]:+.3f}, pmra {p[2] - dr4[1]:+.3f}, pmdec {p[3] - dr4[2]:+.3f} (compare the primary prediction medians above)')
u = ccd['used'] & (ccd['jd_obs'] >= sim.DR3WIN[0]) & (ccd['jd_obs'] <= sim.DR3WIN[1])
s, c = np.sin(np.radians(ccd['th'][u])), np.cos(np.radians(ccd['th'][u])); tau = (ccd['jd_bary'][u] - sim.JD16) / 365.25
A5 = np.c_[s, c, s * tau, c * tau, ccd['fal'][u]]
for lab, jit in (('CCD level, weights 1/sigma^2', 0.0), ('CCD level, weights 1/(sigma^2+0.76^2)', 0.76)):
    Wt = 1 / (ccd['sw'][u] ** 2 + jit ** 2); N = A5.T @ (A5 * Wt[:, None]); cv = np.linalg.inv(N); q = cv @ (A5.T @ (Wt * ccd['w'][u])); ee = np.sqrt(np.diag(cv))
    rr = ccd['w'][u] - A5 @ q; chi = float(np.sum(Wt * rr ** 2)); n = int(u.sum())
    # excess noise that brings chi2/dof to 1 (AGIS-like, approximate)
    lo, hi = 0.0, 50.0
    for _ in range(60):
        mid = (lo + hi) / 2; Wm = 1 / (ccd['sw'][u] ** 2 + mid ** 2); Nm = A5.T @ (A5 * Wm[:, None]); qm = np.linalg.solve(Nm, A5.T @ (Wm * ccd['w'][u]))
        cm = float(np.sum(Wm * (ccd['w'][u] - A5 @ qm) ** 2)) / (n - 5); lo, hi = (mid, hi) if cm > 1 else (lo, mid)
    P(f'{lab} ({n} obs): plx {q[4]:.3f} +- {ee[4]:.3f}, pmra {q[2]:.3f} +- {ee[2]:.3f}, pmdec {q[3]:.3f} +- {ee[3]:.3f}; chi2 {chi:.0f} for {n - 5} dof; '
      f'excess noise for chi2/dof = 1: {lo:.2f} mas')
    P(f'   minus DR3 published: plx {q[4] - v3[0]:+.3f}, pmra {q[2] - v3[1]:+.3f}, pmdec {q[3] - v3[2]:+.3f}')
open(sim.OUT + '/sim_results.txt', 'w').write('\n'.join(L) + '\n')
def clean(x):
    if isinstance(x, dict): return {k: clean(v) for k, v in x.items()}
    if isinstance(x, (np.floating, float)): return float(x)
    if isinstance(x, (np.bool_, bool)): return bool(x)
    return x
json.dump(clean(results), open(sim.OUT + '/sim_results.json', 'w'), indent=1)
