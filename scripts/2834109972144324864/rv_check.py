"""rv_check.py - write ExoPlanetLab RV files from DR4 epoch RVs (valid, non-outlier) and test them against the DR4 catalogue orbit:
(a) K1, gamma fitted linearly with P, e, T_peri, omega fixed to the DR4 row; (b) free Keplerian (P, e, omega, T, K, gamma; scipy)."""
import os, sys, numpy as np, pandas as pd
from astropy.table import Table
from scipy.optimize import least_squares
V = sys.argv[1]; N = os.path.join(os.path.dirname(V), 'novelty')
REF = 2457936.875; OFF = 2455197.5 - REF   # obs_time_rv is BJD(TCB) - 2455197.5
o = pd.read_csv(os.path.join(N, 'orbits_m2gt1p2.csv'), dtype={'source_id': str}, low_memory=False)
def kep(t, P, e, T, om):
    M = 2*np.pi*(t - T)/P; E = M.copy()
    for _ in range(60): E = E - (E - e*np.sin(E) - M)/(1 - e*np.cos(E))
    nu = 2*np.arctan2(np.sqrt(1+e)*np.sin(E/2), np.sqrt(1-e)*np.cos(E/2))
    return np.cos(nu + om) + e*np.cos(om)
for sid in sys.argv[2:]:
    d = Table.read(f'{V}/data/{sid}/epoch_parameters_rvs_single/table.xml').to_pandas()
    print(f'== {sid}: {len(d)} epochs; rv_assumed_sb2 {d.rv_assumed_sb2.value_counts().to_dict()}; emission {d.emission_lines.value_counts().to_dict() if "emission_lines" in d else "-"}')
    d = d[(d.rv_validity_flag == True) & (d.outlier_status == 0) & d.radial_velocity.notna()]
    t = d.obs_time_rv.values + OFF; v = d.radial_velocity.values; s = d.radial_velocity_error.values
    os.makedirs(f'{V}/rv', exist_ok=True)
    with open(f'{V}/rv/{sid}_rv.csv', 'w') as f:
        f.write(f'# DR4 epoch RVs (EPOCH_PARAMETERS_RVS_SINGLE), source_id {sid}; valid & outlier_status==0; n={len(t)}\n# TIME_REF_JD = {REF}\n'
                '# Columns: time(d) = BJD_TCB - 2457936.875 (J2017.5), rv(m/s), rv_err(m/s), instrument\n')
        for a, b, c in zip(t, v, s): f.write(f'{a:.6f},{b*1000:.1f},{c*1000:.1f},GaiaRVS\n')
    r = o[o.source_id == sid].sort_values('significance', ascending=False).iloc[0]
    P, e, om, Tp = r.period, r.eccentricity, np.radians(r.arg_periastron), r.t_periastron
    print(f'   DR4 orbit: {r.solution_type} P {P:.2f} e {e:.3f} omega {r.arg_periastron:.1f} Tp {Tp:.2f} K1 {r.semi_amplitude_primary:.2f}+-{r.semi_amplitude_primary_error:.2f} gamma {r.center_of_mass_velocity:.2f}')
    X = np.vstack([kep(t, P, e, Tp, om), np.ones_like(t)]).T; W = 1/s
    (K, g), *_ = np.linalg.lstsq(X*W[:, None], v*W, rcond=None); res = v - X @ [K, g]
    chi2 = np.sum((res/s)**2); print(f'   (a) fixed DR4 shape: K1 {K:.2f} gamma {g:.2f}; chi2/dof {chi2/(len(t)-2):.2f}; rms {res.std():.2f} vs median err {np.median(s):.2f}')
    print(f'       constant-velocity model: chi2/dof {np.sum(((v-np.average(v,weights=W**2))/s)**2)/(len(t)-1):.1f}')
    f0 = lambda p: (v - (p[5] + p[4]*kep(t, p[0], np.clip(p[1], 0, .95), p[3], p[2])))/s
    best = None
    for dP in [0.95, 1, 1.05]:
        for om0 in np.radians([0, 90, 180, 270]):
            sol = least_squares(f0, [P*dP, e, om0, Tp, abs(K), g], bounds=([P*0.5, 0, -10, Tp-3*P, 0, -500], [P*2, 0.95, 20, Tp+3*P, 300, 500]))
            if best is None or sol.cost < best.cost: best = sol
    p = best.x; c2 = 2*best.cost
    print(f'   (b) free Keplerian: P {p[0]:.1f} e {p[1]:.3f} omega {np.degrees(p[2])%360:.1f} K1 {p[4]:.2f} gamma {p[5]:.2f}; chi2/dof {c2/(len(t)-6):.2f}')
