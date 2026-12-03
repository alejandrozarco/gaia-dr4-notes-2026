"""rv_check.py <nss_two_body_orbit.csv> <EPOCH_PARAMETERS_RVS_SINGLE votable> <out: velocities used .csv> <out: residuals .csv>
Tests the Gaia DR4 epoch radial velocities (valid, outlier_status == 0) against the DR4 catalogue orbit (DPAC's, not ours):
(a) K1 and gamma fitted with P, e, T_periastron and omega fixed at the catalogue values; (b) free Keplerian fit from several
starts; (c) period scan of the velocities alone (sinusoid); and the epochs that were left out. Times: obs_time_rv is
BJD(TCB) - 2455197.5; the catalogue t_periastron is counted from J2017.5 = JD 2457936.875."""
import sys, numpy as np, pandas as pd
from astropy.table import Table
from scipy.optimize import least_squares
ORB, EPO, OUT_RV, OUT_RES = sys.argv[1:5]
REF = 2457936.875; OFF = 2455197.5 - REF
o = pd.read_csv(ORB); r = o[o.semi_amplitude_primary.notna()].iloc[0]; sid = int(r.source_id)
print(f'reference catalogue row: {r.solution_type}')
def kep(t, P, e, T, om):
    M = 2*np.pi*(t - T)/P; E = M.copy()
    for _ in range(60): E = E - (E - e*np.sin(E) - M)/(1 - e*np.cos(E))
    nu = 2*np.arctan2(np.sqrt(1+e)*np.sin(E/2), np.sqrt(1-e)*np.cos(E/2))
    return np.cos(nu + om) + e*np.cos(om)
d0 = Table.read(EPO).to_pandas()
print(f'== {sid}: {len(d0)} epochs')
for c in ['rv_validity_flag', 'outlier_status', 'rv_assumed_sb2', 'emission_lines']:
    if c in d0: print(f'   {c}: {d0[c].value_counts(dropna=False).to_dict()}')
d = d0[(d0.rv_validity_flag == True) & (d0.outlier_status == 0) & d0.radial_velocity.notna()]
t = d.obs_time_rv.values + OFF; v = d.radial_velocity.values; s = d.radial_velocity_error.values
with open(OUT_RV, 'w') as f:
    f.write(f'# Gaia DR4 epoch radial velocities (EPOCH_PARAMETERS_RVS_SINGLE), source_id {sid}; valid and outlier_status == 0; n = {len(t)}\n'
            '# time_d = BJD(TCB) - 2457936.875 (J2017.5); velocities in km/s\ntime_d,rv_kms,rv_err_kms\n')
    for a, b, c in zip(t, v, s): f.write(f'{a:.6f},{b:.3f},{c:.3f}\n')
P, e, om, Tp = r.period, max(r.eccentricity, 0), np.radians(r.arg_periastron), r.t_periastron
print(f'   n used {len(t)}; span {t.min():.0f} to {t.max():.0f} d ({t.max()-t.min():.0f} d); median err {np.median(s):.2f} km/s')
print(f'   catalogue orbit: P {P:.4f} e {e:.3f} omega {r.arg_periastron:.1f} Tp {Tp:.2f} K1 {r.semi_amplitude_primary:.2f}+-{r.semi_amplitude_primary_error:.2f} gamma {r.center_of_mass_velocity:.2f}')
X = np.vstack([kep(t, P, e, Tp, om), np.ones_like(t)]).T; W = 1/s
(K, g), *_ = np.linalg.lstsq(X*W[:, None], v*W, rcond=None); res = v - X @ [K, g]
cov = np.linalg.inv((X*W[:, None]).T @ (X*W[:, None]))
chi2 = np.sum((res/s)**2)
print(f'   (a) catalogue shape fixed: K1 {K:.2f}+-{np.sqrt(cov[0,0]):.2f} gamma {g:.2f}; chi2/dof {chi2/(len(t)-2):.2f}; rms {res.std():.2f} vs median err {np.median(s):.2f}; max |res/err| {np.max(np.abs(res/s)):.1f}; n |res/err|>3: {np.sum(np.abs(res/s)>3)}')
vm = np.average(v, weights=W**2); c0 = np.sum(((v-vm)/s)**2)
print(f'       constant-velocity model: chi2/dof {c0/(len(t)-1):.2f}  (delta chi2 vs (a): {c0-chi2:.1f} for 1 extra parameter)')
f0 = lambda p: (v - (p[5] + p[4]*kep(t, p[0], np.clip(p[1], 0, .95), p[3], p[2])))/s
best = None
for dP in [0.98, 1, 1.02]:
    for om0 in np.radians([0, 90, 180, 270]):
        try:
            sol = least_squares(f0, [P*dP, min(e, .9), om0, Tp, max(abs(K), .1), g], bounds=([P*0.5, 0, -10, Tp-3*P, 0, -500], [P*2, 0.95, 20, Tp+3*P, 300, 500]))
        except Exception: continue
        if best is None or sol.cost < best.cost: best = sol
p = best.x; c2 = 2*best.cost
J = best.jac; pc = np.sqrt(np.diag(np.linalg.pinv(J.T @ J)))
print(f'   (b) free Keplerian near catalogue P: P {p[0]:.4f}+-{pc[0]:.4f} e {p[1]:.3f}+-{pc[1]:.3f} omega {np.degrees(p[2])%360:.1f} K1 {p[4]:.2f}+-{pc[4]:.2f} gamma {p[5]:.2f}; chi2/dof {c2/max(len(t)-6,1):.2f}')
span = t.max() - t.min()
fr = np.linspace(1/(2*span), 1/1.1, 60000); bc = []
for f in fr:
    A = np.vstack([np.sin(2*np.pi*f*t), np.cos(2*np.pi*f*t), np.ones_like(t)]).T
    c, *_ = np.linalg.lstsq(A*W[:, None], v*W, rcond=None); bc.append(np.sum(((v - A@c)/s)**2))
bc = np.array(bc); order = np.argsort(bc); picks = []
for j in order:
    if all(abs(1/fr[j] - 1/fr[k])/(1/fr[k]) > 0.02 for k in picks): picks.append(j)
    if len(picks) == 5: break
print('   (c) period scan of the velocities alone (sinusoid), best distinct periods (d, chi2):', [(round(float(1/fr[j]), 3), round(float(bc[j]), 1)) for j in picks], f'| chi2 const {c0:.1f}')
jP = np.argmin(abs(1/fr - P)); print(f'       chi2 at catalogue P: {bc[jP]:.1f}; grid points with lower chi2: {int(np.sum(bc < bc[jP]))} of {len(fr)}')
bad = d0[~d0.index.isin(d.index) & d0.radial_velocity.notna()]
if len(bad):
    tb = bad.obs_time_rv.values + OFF; mb = g + K*kep(tb, P, e, Tp, om)
    print(f'   epochs left out ({len(bad)}; t, rv, err, valid, outlier_status, res/err against (a)):')
    for a, b_, c_, vf, os_, m in zip(tb, bad.radial_velocity, bad.radial_velocity_error, bad.rv_validity_flag, bad.outlier_status, mb): print(f'     {a:.2f} {b_:.2f} {c_:.2f} {vf} {os_} {(b_-m)/c_:.1f}')
pd.DataFrame(dict(time_d=t, rv_kms=v, rv_err_kms=s, model_kms=X @ [K, g], residual_kms=res)).round(4).to_csv(OUT_RES, index=False)
