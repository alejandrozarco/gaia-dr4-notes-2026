"""primary_mass.py - M1 from 2MASS Ks (ESA-hosted 2MASS PSC) + DR4 parallax corrected by tentative_parallax_bias, using the
Mann et al. 2019 M_Ks-mass polynomial (n=5, no [Fe/H] term; coefficients as recalled from the paper's Table 6 -- this analysis
could not re-read the paper; cross-checked against DR4 FLAME/GSP-Phot/nss_masses). Plus geometry: a_rel, expected a0 for
dark vs luminous companions, transit window."""
import numpy as np, pandas as pd
D = __import__('sys').argv[1]
g = pd.read_csv(f'{D}/data/dr4_gaia_source.csv').iloc[0]; t = pd.read_csv(f'{D}/data/tmass.csv').iloc[0]
o = pd.read_csv(f'{D}/data/dr4_nss_two_body_orbit.csv'); o = o[o.solution_type == 'AstroSpectroSB1'].iloc[0]
plx = g.parallax - g.tentative_parallax_bias; dm = 5*np.log10(1000/plx) - 5
MK = t.ks_m - dm; MG = g.phot_g_mean_mag - dm
a = [-0.642, -0.208, -8.43e-4, 7.87e-3, 1.42e-4, -2.13e-4]
rng = np.random.default_rng(1); mk = rng.normal(MK, np.hypot(t.ks_msigcom, 0.003), 20000)
M = 10**sum(c*(mk-7.5)**i for i, c in enumerate(a)) * rng.normal(1, 0.02, 20000)   # 2.0% intrinsic scatter (Mann+19)
print(f'plx_corr {plx:.3f} mas (bias {g.tentative_parallax_bias:+.4f}); d {1000/plx:.2f} pc; M_Ks {MK:.3f}; M_G {MG:.3f}; M_W1 {8.905-dm:.3f}')
print(f'M1 Mann19 (n=5, no Fe/H): {np.median(M):.4f} (16-84 {np.percentile(M,16):.4f}-{np.percentile(M,84):.4f})')
print('DR4 comparisons: nss_masses m1 0.2113 (0.2046-0.2183, IsocLum); FLAME 0.2186 (0.207-0.232); GSP-Phot 0.2315; EEM m1_g_rp 0.182 (M4.6)')
m1 = np.median(M); P = o.period/365.25
for lab, m2, beta in [('dark 62 MJ BD', 0.0593, 0.0), ('0.075 Msun (H-burning limit), beta_G~0.01', 0.075, 0.01),
                      ('0.09 Msun M8-ish star, beta_G~0.025', 0.09, 0.025), ('0.12 Msun M6 star, beta_G~0.06', 0.12, 0.06)]:
    arel = ((m1+m2)*P**2)**(1/3); a0 = arel*plx*(m2/(m1+m2) - beta)
    print(f'  {lab}: a_rel {arel:.4f} AU = {arel*215.032:.2f} Rsun; predicted a0 {a0:.3f} mas (DR4 {o.semi_major_axis:.3f}+-{o.semi_major_axis_error:.3f})')
arel = ((m1+0.0593)*P**2)**(1/3)*215.032; R1, R2 = 0.25, 0.09
print(f'transit needs |90-i| < {np.degrees(np.arcsin((R1+R2)/arel*(1+o.eccentricity))):.2f} deg (generous, at periastron); DR4 i {o.inclination:.2f}+-{o.inclination_error:.2f} -> |90-i| {abs(90-o.inclination):.1f} deg')
print(f'geometric transit prob (random orientation) {(R1+R2)/arel/(1-o.eccentricity**2):.3f}; central duration ~{o.period/np.pi*R1/arel*24:.1f} h; depth ~{(R2/R1)**2*100:.0f}%')
