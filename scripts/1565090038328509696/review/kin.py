"""Relative motion, escape speed, and chance-alignment estimates."""
import numpy as np, pandas as pd
R = 'work/review'
k = 4.740470
t = dict(pmra=114.5537, epmra=0.0972, pmdec=-11.6060, epmdec=0.0957, plx=40.6644, eplx=0.1681)
alcor = {'Alcor DR4 (2017.5 inst.)': (112.6136, 0.0309, -31.1903, 0.0326),
         'Alcor EDR3 (2016 inst.)': (113.370, 0.174, -29.498, 0.216),
         'Alcor HGCA long-term (Hip-Gaia 1991-2016 mean)': (117.441, 0.012, -22.199, 0.014),
         'Alcor Hipparcos (1991.3 inst., HGCA-calibrated)': (120.258, 0.350, -16.587, 0.395)}
plxA, eplxA = 40.5872, 0.0581
d = 1000/plxA
sep = 32.84; rp = sep*d
print(f'distance {d:.2f} pc; projected separation {sep:.2f}" = {rp:.0f} au')
for M in (2.05, 2.2, 2.4):
    print(f'  v_esc(r_proj, M={M}) = {42.1219*np.sqrt(M/rp):.2f} km/s ; v_circ = {29.7847*np.sqrt(M/rp):.2f} km/s')
rows = []
for n, (pa, epa, pd_, epd) in alcor.items():
    dra, ddec = t['pmra']-pa, t['pmdec']-pd_
    dpm = np.hypot(dra, ddec); e = np.hypot(np.hypot(t['epmra'], epa)*dra/dpm, np.hypot(t['epmdec'], epd)*ddec/dpm)
    v = k*dpm/plxA
    rows.append([n, dra, ddec, dpm, e, v]); print(f'  vs {n:48s}: dpm=({dra:+.2f},{ddec:+.2f}) |{dpm:.2f}+-{e:.2f}| mas/yr -> {v:.2f} km/s')
# Alcor A orbital reflex: spread of A's own pm over 26 yr
pmA = np.array([[v[0], v[2]] for v in alcor.values()])
print(f'  Alcor A pm change Hip(1991.3)->DR4(2017.5): {np.hypot(*(pmA[0]-pmA[3])):.1f} mas/yr = {k*np.hypot(*(pmA[0]-pmA[3]))/plxA:.2f} km/s (orbital reflex from Alcor B; barycentre pm unknown at this level)')
dplx = t['plx']-plxA; edplx = np.hypot(t['eplx'], eplxA)
dd = dplx/plxA**2*1000*206265
print(f'  dplx = {dplx:+.3f} +- {edplx:.3f} mas -> radial offset {dd:+.0f} +- {edplx/plxA**2*1000*206265:.0f} au (1 sigma)')
pd.DataFrame(rows, columns=['reference', 'dpmra', 'dpmdec', 'dpm', 'e_dpm', 'dvtan_kms']).to_csv(R + '/relative_motion.csv', index=False)

# ---- chance alignment, field L0-L3.5 dwarfs (K21 Table 15 and Bardalez Gagliuffi+2019 as quoted in K21)
n_K21 = (0.31+0.63+0.47+0.28)*1e-3; n_BG19 = (0.75+1.02+0.78+0.58)*1e-3
Om = np.pi*(sep/206265)**2
nsig = 3; dlo = 1000/(t['plx']+nsig*edplx); dhi = 1000/(t['plx']-nsig*edplx)
V = Om/3*(dhi**3-dlo**3)
# velocity fraction: Monte Carlo field velocity ellipsoid (thin-disc-like UCDs; assumed sigma_UVW=(30,20,17), mean=(-10,-20,-7) km/s rel. Sun)
rng = np.random.default_rng(1)
N = 2_000_000
U = rng.normal(-10, 30, N); Vv = rng.normal(-20, 20, N); W = rng.normal(-7, 17, N)
ra, dec = np.radians(201.30792), np.radians(54.99695)
# Galactic->ICRS: use astropy for the rotation matrix
from astropy.coordinates import SkyCoord, Galactic, ICRS, CartesianRepresentation
import astropy.units as u
gal = SkyCoord(CartesianRepresentation([1, 0, 0], [0, 1, 0], [0, 0, 1]), frame=Galactic).transform_to(ICRS()).cartesian
Mt = np.vstack([gal.x.value, gal.y.value, gal.z.value])  # columns: ICRS vectors of Galactic X,Y,Z unit vectors
vx, vy, vz = Mt @ np.vstack([U, Vv, W])
e_ra = np.array([-np.sin(ra), np.cos(ra), 0]); e_de = np.array([-np.sin(dec)*np.cos(ra), -np.sin(dec)*np.sin(ra), np.cos(dec)])
vra = e_ra @ np.vstack([vx, vy, vz]); vde = e_de @ np.vstack([vx, vy, vz])
vA = np.array([117.441, -22.199])*k/plxA
for tol in (2.3, 3.0):
    f_v = np.mean(np.hypot(vra-vA[0], vde-vA[1]) < tol)
    print(f'  field velocity fraction within {tol} km/s of Alcor HGCA v_tan: {f_v:.2e}')
f_v = np.mean(np.hypot(vra-vA[0], vde-vA[1]) < 3.0)
for lab, n in (('K21', n_K21), ('BG19', n_BG19)):
    print(f'  {lab}: n(L0-L3.5)={n:.2e} pc^-3; V(33", +-3sig plx)={V:.2e} pc^3; N_exp={n*V:.2e} (pos+plx); x f_v -> {n*V*f_v:.2e}')
