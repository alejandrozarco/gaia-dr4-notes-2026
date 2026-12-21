"""loo_visits.py (deviations_log E10, post hoc, no threshold): the primary simulation with one visit (transits < 1 d apart) of the
24 DR3-window transits left out at a time; same correlated orbit draws (seed 20261221) as main_sim.py. Writes out/loo_visits.txt."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
import sim
o, g, d3, d2 = sim.rows()
C7 = np.loadtxt(sim.OUT + '/corr_decoded_C7.txt')
d = sim.draws(o, float(g.tentative_parallax_bias), 400, np.random.default_rng(20261221), C7)
w = pd.read_csv(sim.OUT + '/sampling_dr3_window.csv').sort_values('jd_obs').reset_index(drop=True)
visit = np.r_[0, np.cumsum(np.diff(w.jd_obs.values) > 1)]
v3 = np.array([d3.parallax, d3.pmra, d3.pmdec]); e3 = np.array([d3.parallax_error, d3.pmra_error, d3.pmdec_error])
dr4 = np.array([g.parallax, g.pmra, g.pmdec]); e4 = np.array([g.parallax_error, g.pmra_error, g.pmdec_error])
L = ['visit left out | year | n transits left | z(plx, pmra, pmdec) | AEN proxy p2.5/p50/p97.5 | verdict']
pred = sim.predict(w.jd_bary.values, w.th.values, w.fal.values, d)
r = sim.summarize(pred, v3 - dr4, np.sqrt(e3 ** 2 + e4 ** 2), float(d3.astrometric_excess_noise))
L.append(f'none | - | {len(w)} | {r["z"]["d_parallax"]:+.2f}, {r["z"]["d_pmra"]:+.2f}, {r["z"]["d_pmdec"]:+.2f} | '
         f'{r["stats"]["aen"]["p2.5"]:.2f}/{r["stats"]["aen"]["p50"]:.2f}/{r["stats"]["aen"]["p97.5"]:.2f} | {r["verdict"]}')
Z = []
for v in range(visit.max() + 1):
    m = visit != v
    pred = sim.predict(w.jd_bary.values[m], w.th.values[m], w.fal.values[m], d)
    r = sim.summarize(pred, v3 - dr4, np.sqrt(e3 ** 2 + e4 ** 2), float(d3.astrometric_excess_noise))
    yr = 2010.0 + (w.jd_obs.values[~m].mean() - 2455197.5) / 365.25
    Z.append([r['z'][k] for k in ('d_parallax', 'd_pmra', 'd_pmdec')])
    L.append(f'{v} | {yr:.3f} | {int(m.sum())} | {r["z"]["d_parallax"]:+.2f}, {r["z"]["d_pmra"]:+.2f}, {r["z"]["d_pmdec"]:+.2f} | '
             f'{r["stats"]["aen"]["p2.5"]:.2f}/{r["stats"]["aen"]["p50"]:.2f}/{r["stats"]["aen"]["p97.5"]:.2f} | {r["verdict"]}')
Z = np.array(Z)
L.append('range of z over the leave-one-visit-out runs: ' + '; '.join(f'{n} {Z[:, k].min():+.2f} to {Z[:, k].max():+.2f}' for k, n in enumerate(('plx', 'pmra', 'pmdec'))))
L.append(f'max |z| over all runs {np.abs(Z).max():.2f}')
print('\n'.join(L)); open(sim.OUT + '/loo_visits.txt', 'w').write('\n'.join(L) + '\n')
