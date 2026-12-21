"""extra_dr2.py (deviations_log E12, post hoc, no threshold): DR4's real abscissae in the DR2 window fitted with 5 parameters
(per-transit means with equal weights; CCD level with weights and the excess noise that gives chi2/dof = 1), and run D repeated
leaving out one visit at a time (same correlated orbit draws). Writes out/extra_dr2.txt."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
import sim, epoch
o, g, d3, d2 = sim.rows()
tab, ccd, tr = epoch.load(sim.SRC + '/EPOCH_ASTROMETRY_DR4_3431656505612377856.xml')
L = []
def P(s): print(s, flush=True); L.append(s)
v2 = np.array([d2.parallax, d2.pmra, d2.pmdec]); e2 = np.array([d2.parallax_error, d2.pmra_error, d2.pmdec_error])
dr4 = np.array([g.parallax, g.pmra, g.pmdec]); e4 = np.array([g.parallax_error, g.pmra_error, g.pmdec_error])
w = pd.read_csv(sim.OUT + '/sampling_dr2_window.csv').sort_values('jd_obs').reset_index(drop=True)
M, s_, c_ = sim.design5(w.jd_bary.values, w.th.values, w.fal.values)
p, r, aen = sim.fit5(M, w.w_used.values)
P(f'DR2 window, per-transit means, equal weights ({len(w)} transits): plx {p[4]:.3f}, pmra {p[2]:.3f}, pmdec {p[3]:.3f}; AEN-proxy-style rms {aen:.2f} mas')
P(f'   minus DR2 published: plx {p[4] - v2[0]:+.3f}, pmra {p[2] - v2[1]:+.3f}, pmdec {p[3] - v2[2]:+.3f} (DR2 sigmas {e2[0]:.2f}, {e2[1]:.2f}, {e2[2]:.2f})')
P(f'   minus DR4 catalogue: plx {p[4] - dr4[0]:+.3f}, pmra {p[2] - dr4[1]:+.3f}, pmdec {p[3] - dr4[2]:+.3f}')
u = ccd['used'] & (ccd['jd_obs'] >= sim.DR2WIN[0]) & (ccd['jd_obs'] <= sim.DR2WIN[1])
s, c = np.sin(np.radians(ccd['th'][u])), np.cos(np.radians(ccd['th'][u])); tau = (ccd['jd_bary'][u] - sim.JD16) / 365.25
A5 = np.c_[s, c, s * tau, c * tau, ccd['fal'][u]]; n = int(u.sum()); y = ccd['w'][u]; sw = ccd['sw'][u]
Wt = 1 / sw ** 2; cv = np.linalg.inv(A5.T @ (A5 * Wt[:, None])); q = cv @ (A5.T @ (Wt * y)); chi = float(np.sum(Wt * (y - A5 @ q) ** 2))
lo, hi = 0.0, 50.0
for _ in range(60):
    mid = (lo + hi) / 2; Wm = 1 / (sw ** 2 + mid ** 2); qm = np.linalg.solve(A5.T @ (A5 * Wm[:, None]), A5.T @ (Wm * y))
    cm = float(np.sum(Wm * (y - A5 @ qm) ** 2)) / (n - 5); lo, hi = (mid, hi) if cm > 1 else (lo, mid)
P(f'DR2 window, CCD level, weights 1/sigma^2 ({n} obs): plx {q[4]:.3f} +- {np.sqrt(cv[4, 4]):.3f}, pmra {q[2]:.3f}, pmdec {q[3]:.3f}; chi2 {chi:.0f} for {n - 5} dof; '
  f'excess noise for chi2/dof = 1: {lo:.2f} mas; median CCD error {np.median(sw):.2f} mas')
P(f'   minus DR2 published: plx {q[4] - v2[0]:+.3f}, pmra {q[2] - v2[1]:+.3f}, pmdec {q[3] - v2[2]:+.3f}')
C7 = np.loadtxt(sim.OUT + '/corr_decoded_C7.txt')
d = sim.draws(o, float(g.tentative_parallax_bias), 400, np.random.default_rng(20261221), C7)
visit = np.r_[0, np.cumsum(np.diff(w.jd_obs.values) > 1)]
P('run D leaving out one visit: visit | year | n | z(plx, pmra, pmdec) | AEN proxy p5/p50 | verdict')
for v in range(visit.max() + 1):
    m = visit != v
    pred = sim.predict(w.jd_bary.values[m], w.th.values[m], w.fal.values[m], d)
    rr = sim.summarize(pred, v2 - dr4, np.sqrt(e2 ** 2 + e4 ** 2), float(d2.astrometric_excess_noise))
    yr = 2010.0 + (w.jd_obs.values[~m].mean() - 2455197.5) / 365.25
    P(f'  {v} | {yr:.3f} | {int(m.sum())} | {rr["z"]["d_parallax"]:+.2f}, {rr["z"]["d_pmra"]:+.2f}, {rr["z"]["d_pmdec"]:+.2f} | '
      f'{rr["stats"]["aen"]["p5"]:.2f}/{rr["stats"]["aen"]["p50"]:.2f} | {rr["verdict"]}')
open(sim.OUT + '/extra_dr2.txt', 'w').write('\n'.join(L) + '\n')
