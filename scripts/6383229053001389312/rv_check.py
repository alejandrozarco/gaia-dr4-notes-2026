"""rv_check.py - adapted from code/rv_check.py for 6383229053001389312: write the ExoPlanetLab RV file from DR4 epoch RVs
(valid, outlier_status==0) and test them against the DR4 AstroSpectroSB1 row: (a) K1, gamma linear with P,e,Tp,omega fixed;
(b) free Keplerian; plus counts of invalid/outlier epochs and their residuals against model (a)."""
import os, sys, numpy as np, pandas as pd
from astropy.table import Table
from scipy.optimize import least_squares
V = sys.argv[1]; sid = '6383229053001389312'
REF = 2457936.875; OFF = 2455197.5 - REF
o = pd.read_csv(f'{V}/data/dr4_nss_two_body_orbit.csv'); r = o[o.solution_type == 'AstroSpectroSB1'].iloc[0]
def kep(t, P, e, T, om):
    M = 2*np.pi*(t - T)/P; E = M.copy()
    for _ in range(60): E = E - (E - e*np.sin(E) - M)/(1 - e*np.cos(E))
    nu = 2*np.arctan2(np.sqrt(1+e)*np.sin(E/2), np.sqrt(1-e)*np.cos(E/2))
    return np.cos(nu + om) + e*np.cos(om)
d0 = Table.read(f'{V}/data/{sid}/epoch_parameters_rvs_single/table.xml').to_pandas()
print(f'== {sid}: {len(d0)} epochs; columns: {list(d0.columns)}')
for c in ['rv_validity_flag', 'outlier_status', 'rv_assumed_sb2', 'emission_lines']:
    if c in d0: print(f'   {c}: {d0[c].value_counts(dropna=False).to_dict()}')
d = d0[(d0.rv_validity_flag == True) & (d0.outlier_status == 0) & d0.radial_velocity.notna()]
t = d.obs_time_rv.values + OFF; v = d.radial_velocity.values; s = d.radial_velocity_error.values
with open(f'{V}/rv/{sid}_rv.csv', 'w') as f:
    f.write(f'# DR4 epoch RVs (EPOCH_PARAMETERS_RVS_SINGLE), source_id {sid}; valid & outlier_status==0; n={len(t)}\n# TIME_REF_JD = {REF}\n'
            '# Columns: time(d) = BJD_TCB - 2457936.875 (J2017.5), rv(m/s), rv_err(m/s), instrument\n')
    for a, b, c in zip(t, v, s): f.write(f'{a:.6f},{b*1000:.1f},{c*1000:.1f},GaiaRVS\n')
P, e, om, Tp = r.period, r.eccentricity, np.radians(r.arg_periastron), r.t_periastron
print(f'   n used {len(t)}; span {t.min():.0f} to {t.max():.0f} d; median err {np.median(s):.2f} km/s')
print(f'   DR4 orbit: P {P:.4f} e {e:.3f} omega {r.arg_periastron:.1f} Tp {Tp:.2f} K1 {r.semi_amplitude_primary:.2f}+-{r.semi_amplitude_primary_error:.2f} gamma {r.center_of_mass_velocity:.2f}')
X = np.vstack([kep(t, P, e, Tp, om), np.ones_like(t)]).T; W = 1/s
(K, g), *_ = np.linalg.lstsq(X*W[:, None], v*W, rcond=None); res = v - X @ [K, g]
cov = np.linalg.inv((X*W[:, None]).T @ (X*W[:, None]))
chi2 = np.sum((res/s)**2); print(f'   (a) fixed DR4 shape: K1 {K:.2f}+-{np.sqrt(cov[0,0]):.2f} gamma {g:.2f}; chi2/dof {chi2/(len(t)-2):.2f}; rms {res.std():.2f} vs median err {np.median(s):.2f}; max |res/err| {np.max(np.abs(res/s)):.1f}')
print(f'       constant-velocity model: chi2/dof {np.sum(((v-np.average(v,weights=W**2))/s)**2)/(len(t)-1):.1f}')
f0 = lambda p: (v - (p[5] + p[4]*kep(t, p[0], np.clip(p[1], 0, .95), p[3], p[2])))/s
best = None
for dP in [0.98, 1, 1.02]:
    for om0 in np.radians([0, 90, 180, 270]):
        sol = least_squares(f0, [P*dP, e, om0, Tp, abs(K), g], bounds=([P*0.5, 0, -10, Tp-3*P, 0, -500], [P*2, 0.95, 20, Tp+3*P, 300, 500]))
        if best is None or sol.cost < best.cost: best = sol
p = best.x; c2 = 2*best.cost
J = best.jac; pc = np.sqrt(np.diag(np.linalg.pinv(J.T @ J)))
print(f'   (b) free Keplerian: P {p[0]:.4f}+-{pc[0]:.4f} e {p[1]:.3f}+-{pc[1]:.3f} omega {np.degrees(p[2])%360:.1f} K1 {p[4]:.2f}+-{pc[4]:.2f} gamma {p[5]:.2f}; chi2/dof {c2/(len(t)-6):.2f}')
# blind period scan (circular sinusoid) to see if 12.47 d is the RV-only best period
fr = np.linspace(1/2000, 1/1.1, 200000); best_chi = []
for f in fr[::20]:
    A = np.vstack([np.sin(2*np.pi*f*t), np.cos(2*np.pi*f*t), np.ones_like(t)]).T
    c, *_ = np.linalg.lstsq(A*W[:, None], v*W, rcond=None); best_chi.append(np.sum(((v - A@c)/s)**2))
best_chi = np.array(best_chi); i = np.argsort(best_chi)[:5]
print('   RV-only sinusoid scan, best periods (d, chi2):', [(round(1/fr[::20][j], 3), round(best_chi[j], 1)) for j in i])
bad = d0[~d0.index.isin(d.index) & d0.radial_velocity.notna()]
if len(bad):
    tb = bad.obs_time_rv.values + OFF; mb = g + K*kep(tb, P, e, Tp, om)
    print('   excluded epochs (t, rv, err, valid, outlier, res/err):')
    for a, b_, c_, vf, os_, m in zip(tb, bad.radial_velocity, bad.radial_velocity_error, bad.rv_validity_flag, bad.outlier_status, mb): print(f'     {a:.2f} {b_:.2f} {c_:.2f} {vf} {os_} {(b_-m)/c_:.1f}')
pd.DataFrame(dict(t=t, rv=v, err=s, model_a=X @ [K, g], res=res)).to_csv(f'{V}/data/rv_epochs_resid.csv', index=False)
