"""q3_fit.py -- note 13: DR4 per-transit RVS velocities of the TOI-1131 host vs the DPAC SB1 orbit; residual periodogram;
sinusoid at the TOI period (0.586036569 d, ExoFOP) with free phase. obs_time_rv taken as BJD - 2455197.5 (Gaia time origin J2010.0);
DPAC t_periastron relative to J2017.5 (JD 2457936.875). Usage: python3 -I q3_fit.py <nss_two_body_orbit csv> <folder with rv_epochs.csv>
(repository copy: the two input paths are now given directly; the analysis is unchanged)"""
import sys, os, json
L, D = sys.argv[1], sys.argv[2]
import numpy as np, pandas as pd
from scipy.optimize import least_squares
SID = '1625373404725030528'; PT = 0.586036569
o = pd.read_csv(L, dtype={'source_id': str}); r = o[(o.source_id == SID) & (o.solution_type == 'SB1')].iloc[0]
d = pd.read_csv(D + '/rv_epochs.csv')
d = d[(d.rv_validity_flag == 1) & np.isfinite(d.radial_velocity)]
t = d.obs_time_rv.values + 2455197.5; v = d.radial_velocity.values; e = d.radial_velocity_error.values
def kep(M, ec):
    E = M.copy()
    for _ in range(80): E = E - (E - ec * np.sin(E) - M) / (1 - ec * np.cos(E))
    return E
def rvm(t, P, Tp, ec, w, K, g):
    M = 2 * np.pi * (((t - Tp) / P) % 1); E = kep(M, ec)
    nu = 2 * np.arctan2(np.sqrt(1 + ec) * np.sin(E / 2), np.sqrt(1 - ec) * np.cos(E / 2))
    return g + K * (np.cos(nu + w) + ec * np.cos(w))
p0 = [r.period, 2457936.875 + r.t_periastron, r.eccentricity, np.radians(r.arg_periastron), r.semi_amplitude_primary, r.center_of_mass_velocity]
res0 = v - rvm(t, *p0)
f = least_squares(lambda p: (v - rvm(t, *p)) / e, p0, bounds=([500, -np.inf, 0, -10, 0, -100], [3000, np.inf, 0.95, 10, 50, 100]))
res = v - rvm(t, *f.x); chi = float(np.sum((res / e) ** 2)); dof = len(v) - 6
out = dict(n=len(v), n_outlier_flag=int((d.outlier_status != 0).sum()), time_span_d=float(np.ptp(t)),
           dpac_params=dict(P=p0[0], Tp=p0[1], e=p0[2], w_deg=float(np.degrees(p0[3])), K=p0[4], gamma=p0[5]),
           dpac_resid_rms=float(np.std(res0)), dpac_chi2=float(np.sum((res0 / e) ** 2)), refit=dict(P=f.x[0], e=f.x[2], K=f.x[4], gamma=f.x[5]),
           refit_resid_rms=float(np.std(res)), refit_chi2=chi, refit_dof=dof, median_err=float(np.median(e)))
# sinusoid at the TOI period on refit residuals (free phase): weighted LSQ
def sinfit(P, y):
    X = np.column_stack([np.ones_like(t), np.sin(2 * np.pi * t / P), np.cos(2 * np.pi * t / P)]) / e[:, None]
    c, *_ = np.linalg.lstsq(X, y / e, rcond=None); cov = np.linalg.inv(X.T @ X); A = np.hypot(c[1], c[2])
    chi1 = float(np.sum((y / e - X @ c) ** 2)); s2 = max(1, chi1 / (len(y) - 3))
    sA = float(np.sqrt(s2 * (cov[1, 1] + cov[2, 2]) / 2)); return A, sA, chi1
A, sA, chi1 = sinfit(PT, res)
# empirical distribution of best-fit amplitude over a frequency grid 0.2-5 d (excluding +-1 % of the TOI period) -> false-alarm level
Ps = 1 / np.linspace(1 / 5.0, 1 / 0.2, 40000); amps = np.array([sinfit(P, res)[0] for P in Ps])
far = float(np.mean(amps >= A)); keep = np.abs(Ps / PT - 1) > 0.01
# injection: amplitude recoverable at 3 sigma, random phases, at the TOI period
rng = np.random.default_rng(1); lim = None
for K in np.arange(0.1, 5.01, 0.05):
    det = 0
    for k in range(200):
        ph = rng.uniform(0, 2 * np.pi); y = res + K * np.sin(2 * np.pi * t / PT + ph) + 0 * t
        a, s, _ = sinfit(PT, y); det += a / s >= 3
    if det >= 0.95 * 200: lim = float(K); break
# FOV pairs (same transit pair ~0.074 d apart)
pairs = []
for i in range(len(t) - 1):
    if t[i + 1] - t[i] < 0.2: pairs.append(dict(dt_d=float(t[i + 1] - t[i]), dv=float(v[i + 1] - v[i]), sig=float(np.hypot(e[i], e[i + 1])),
                                                  dphase_TOI=float(((t[i + 1] - t[i]) / PT) % 1)))
MJ_K = 28.4329 * (PT / 365.25) ** (-1 / 3) * 1.162 ** (-2 / 3) / 1000   # km/s per Jupiter mass (m sin i), host m1 1.162 (DPAC nss_masses)
out.update(toi_period=PT, sin_amp_kms=A, sin_amp_err_kms=sA, sin_amp_snr=A / sA, frac_grid_amp_ge=far, grid_amp_median=float(np.median(amps[keep])),
           grid_amp_max=float(np.max(amps[keep])), K_detect95_3sig_kms=lim, kms_per_MJ_msini=MJ_K,
           msini_limit_MJ=(lim / MJ_K if lim else None), fov_pairs=pairs)
json.dump(out, open(D + '/q3_fit.json', 'x'), indent=1, default=float)
print(json.dumps(out, indent=1, default=float))
