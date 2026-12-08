"""velocity_check.py: velocities of TOI-124 from outside Gaia against DPAC's gaiadr4.rvs_two_body_orbit (note 8 update of
2026-12-08; data file 11 (iii) and the derived columns of data file 12). Run from the repository root; writes
work/velocity_check.txt.

Reads data/4656539225192186112/04a_gaia_dr4_rvs_two_body_orbit.csv and 12_coralie_dace_velocities.csv.
Model: v = gamma + K1 (cos(nu + omega) + e cos omega), time of periastron t_periastron days after J2017.5 = JD 2457936.875.
- CORALIE (DACE): prediction and O-C per point; for the six points kept (used = 1) the weighted mean offset, chi2 and rms about it.
- Orbit errors: 20000 draws (fixed seed 1) of gamma and K1 (correlation center_of_mass_vel_semi_ampl_corr kept) and of P,
  t_periastron, e and omega (independent, normal): 16-84 % of the mean prediction over the six dates (minus the best prediction),
  of the predicted rise from the first to the sixth point, and of the prediction for the APOGEE visit.
- APOGEE DR17 visit (MJD 58506, JD 2458506.537): prediction, its 16-84 % range and the orbital phase.
- CORALIE drift noted on ExoFOP (2018-09-13 to 2018-12-07 = MJD 58374-58459): predicted velocities at both dates, mean slope,
  and the local slope at MJD 58374, 58402, 58430 and 58459."""
import os, numpy as np, pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
DD = os.path.join(ROOT, 'data', '4656539225192186112')
REF = 2457936.875
out = []
def P(s=''): print(s); out.append(s)

o = pd.read_csv(os.path.join(DD, '04a_gaia_dr4_rvs_two_body_orbit.csv'), dtype={'source_id': str}).iloc[0]
p0 = dict(P=o.period, Tp=REF + o.t_periastron, e=o.eccentricity, w=o.arg_periastron, K=o.semi_amplitude_primary, g=o.center_of_mass_velocity)
def model(t, P, Tp, e, w, K, g):
    M = 2 * np.pi * (np.asarray(t, float) - Tp) / P; E = M.copy()
    for _ in range(60): E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    nu = 2 * np.arctan2(np.sqrt(1 + e) * np.sin(E / 2), np.sqrt(1 - e) * np.cos(E / 2))
    return g + K * (np.cos(nu + np.radians(w)) + e * np.cos(np.radians(w)))

V = pd.read_csv(os.path.join(DD, '12_coralie_dace_velocities.csv'))
JD_APO = 2458506.537
t = np.r_[V.bjd.values, JD_APO]; v = V.rv_kms.values; s = V.rv_err_kms.values
m0 = model(t, **p0)
P('TOI-124: velocities outside Gaia against gaiadr4.rvs_two_body_orbit (data files 04a, 12; scripts/4656539225192186112/velocity_check.py)')
P('  orbit: P %.3f d, e %.5f, omega %.3f deg, K1 %.3f km/s, gamma %.3f km/s, t_periastron %.4f d after J2017.5 (JD %.4f)' % (
    p0['P'], p0['e'], p0['w'], p0['K'], p0['g'], o.t_periastron, p0['Tp']))

# orbit errors (draw order as in the original check: gamma-K1 pair, then P, t_periastron, e, omega)
rng = np.random.default_rng(1); ND = 20000
rho = o.center_of_mass_vel_semi_ampl_corr; sg, sk = o.center_of_mass_velocity_error, o.semi_amplitude_primary_error
gk = rng.multivariate_normal([p0['g'], p0['K']], [[sg**2, rho * sg * sk], [rho * sg * sk, sk**2]], ND)
Pd = rng.normal(p0['P'], o.period_error, ND); Tpd = rng.normal(p0['Tp'], o.t_periastron_error, ND)
ed = rng.normal(p0['e'], o.eccentricity_error, ND); wd = rng.normal(p0['w'], o.arg_periastron_error, ND)
sims = np.array([model(t, Pd[i], Tpd[i], ed[i], wd[i], gk[i, 1], gk[i, 0]) for i in range(ND)])
lo, hi = np.percentile(sims, [16, 84], axis=0)

P(); P('CORALIE (DACE, data file 12): BJD  rv +- err | predicted (16-84 %) | O-C | used')
for i in range(len(V)):
    P('  %.5f %9.4f +- %.4f | %8.3f (%.1f-%.1f) | %+7.3f | %d' % (V.bjd[i], v[i], s[i], m0[i], lo[i], hi[i], v[i] - m0[i], V.used[i]))
d12 = np.max(np.abs(np.round(m0[:len(V)], 3) - V.dr4_orbit_prediction_kms.values)); d12b = np.max(np.abs(np.round(v - m0[:len(V)], 3) - V.o_minus_c_kms.values))
P('  largest difference from the derived columns of data file 12: prediction %.3f, O-C %.3f km/s' % (d12, d12b))
g = np.where(V.used.values == 1)[0]; r = v[g] - m0[g]; wt = 1 / s[g]**2; off = np.sum(r * wt) / wt.sum()
chi = np.sum(((r - off) / s[g])**2)
P('  points kept (%d): weighted offset %+.3f km/s, chi2 %.1f for %d dof about it, rms %.3f km/s' % (len(g), off, chi, len(g) - 1, np.std(r - off)))
dm = (sims[:, g] - m0[g]).mean(axis=1)
P('  spread of the mean prediction over those dates from the orbit errors (16-84 %%): %+.2f to %+.2f km/s (%d draws, gamma-K1 correlation %.3f)' % (
    *np.percentile(dm, [16, 84]), ND, rho))
rise = sims[:, g[-1]] - sims[:, g[0]]
P('  rise from the first to the last kept point: %.3f km/s observed, %.3f predicted (16-84 %%: %.2f-%.2f)' % (
    v[g[-1]] - v[g[0]], m0[g[-1]] - m0[g[0]], *np.percentile(rise, [16, 84])))
x = np.where(V.used.values == 0)[0]
if len(x):
    P('  points left out: O-C %s km/s; %.2f km/s apart within %.2f d; CCF contrast %s %% (kept %.1f-%.1f), FWHM %s km/s (kept %.1f-%.1f), bisector span %s km/s' % (
        ' and '.join('%+.2f' % (v[i] - m0[i]) for i in x), abs(v[x[-1]] - v[x[0]]), V.bjd[x[-1]] - V.bjd[x[0]],
        ' and '.join('%.1f' % V.ccf_contrast_pct[i] for i in x), V.ccf_contrast_pct[g].min(), V.ccf_contrast_pct[g].max(),
        ' and '.join('%.1f' % V.ccf_fwhm_kms[i] for i in x), V.ccf_fwhm_kms[g].min(), V.ccf_fwhm_kms[g].max(),
        ' and '.join('%.1f' % V.bis_span_kms[i] for i in x)))

P(); P('APOGEE DR17 visit, JD %.3f (MJD %.3f): predicted %.2f km/s (16-84 %%: %.2f-%.2f), orbital phase %.2f' % (
    JD_APO, JD_APO - 2400000.5, m0[-1], lo[-1], hi[-1], ((JD_APO - p0['Tp']) / p0['P']) % 1))
rng2 = np.random.default_rng(1)   # the same draws with all errors independent (gamma-K1 correlation set to 0), for comparison
gk2 = rng2.multivariate_normal([p0['g'], p0['K']], [[sg**2, 0], [0, sk**2]], ND)
a2 = model(JD_APO, rng2.normal(p0['P'], o.period_error, ND), rng2.normal(p0['Tp'], o.t_periastron_error, ND),
           rng2.normal(p0['e'], o.eccentricity_error, ND), rng2.normal(p0['w'], o.arg_periastron_error, ND), gk2[:, 1], gk2[:, 0])
P('  with all orbit errors independent: 16-84 %% %.2f-%.2f km/s' % tuple(np.percentile(a2, [16, 84])))

P(); P('CORALIE drift (ExoFOP note: 2018-09-13 to 2018-12-07), predicted from the orbit')
mj = np.array([58374.0, 58459.0]); vv = model(mj + 2400000.5, **p0)
P('  MJD %.0f -> %.0f: %.1f -> %.1f km/s, mean slope %.1f km/s/yr' % (mj[0], mj[1], vv[0], vv[1], (vv[1] - vv[0]) / (mj[1] - mj[0]) * 365.25))
h = 0.01; loc = []
for mjd in (58374.0, 58402.0, 58430.0, 58459.0):
    jd = mjd + 2400000.5; sl = (model(jd + h, **p0) - model(jd - h, **p0)) / (2 * h) * 365.25; loc.append('%.1f (MJD %.0f)' % (sl, mjd))
P('  local slope (km/s/yr): ' + ', '.join(loc))
os.makedirs('work', exist_ok=True)
open('work/velocity_check.txt', 'w').write('\n'.join(out) + '\n'); print('wrote work/velocity_check.txt')
