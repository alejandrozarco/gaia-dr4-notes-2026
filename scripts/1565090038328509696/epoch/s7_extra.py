"""Extra tests on per-CCD table written by s6_fit.py: all-transit Alcor geometry (incl. AGIS-rejected transits),
residuals of spike-near transits, and nuisance 'pull toward Alcor' terms added to the 5p fit.
usage: python -I s7_extra.py <dl_dir> <out_dir> <source_id>"""
import sys, numpy as np, pandas as pd
dl, out, sid = sys.argv[1:4]
ref = pd.read_csv(f'{dl}/gaia_source_ref.csv').set_index('source_id').loc[int(sid)]
c = pd.read_csv(f'{out}/per_ccd_{sid}.csv')
pt = pd.read_csv(f'{out}/per_transit_{sid}.csv')
NU = float(ref.pseudocolour)
import xml.etree.ElementTree as ET
from astropy.io.votable import parse_single_table
nu_used = float(parse_single_table(f'{dl}/EPOCH_ASTROMETRY_DR4_{sid}.xml').to_table()['nu_eff_used_in_astrometry'][0])
ALC = (201.30738749, 54.98783223)
da = (ALC[0] - ref.ra) * np.cos(np.radians(ref.dec)) * 3600; dd = (ALC[1] - ref.dec) * 3600; r0 = np.hypot(da, dd)
# all transits (incl. rejected) geometry
a = c.groupby('transit_id').agg(t=('t', 'mean'), theta=('theta', 'mean'), fov=('fov', 'first'), n_ccd=('w', 'size'),
                               n_used=('used', 'sum'), blended=('blended', 'first'), multipeak=('multipeak', 'first'),
                               tproc=('tproc', 'first'), tacq=('tacq', 'first'), f_al=('f_al', 'first')).reset_index()
th = np.radians(a.theta)
a['year'] = 2017.5 + a.t
a['alcor_al_arcsec'] = da * np.sin(th) + dd * np.cos(th)
a['alcor_ac_arcsec'] = -da * np.cos(th) + dd * np.sin(th)
a['min_dist_to_spike_line_arcsec'] = np.minimum(np.abs(a.alcor_al_arcsec), np.abs(a.alcor_ac_arcsec))
a = a.merge(pt[['transit_id', 'res_wmean', 'res_wmean_err', 'vp', 'scan_class', 'scan_vs_line_deg']], on='transit_id', how='left')
a = a.sort_values('t')
a.to_csv(f'{out}/transits_all_alcor_geometry_{sid}.csv', index=False)
pd.set_option('display.width', 250); pd.set_option('display.max_rows', 200)
print(a[['transit_id', 'year', 'fov', 'theta', 'scan_vs_line_deg', 'alcor_al_arcsec', 'alcor_ac_arcsec', 'min_dist_to_spike_line_arcsec',
         'n_ccd', 'n_used', 'tproc', 'tacq', 'blended', 'res_wmean', 'res_wmean_err']].round(3).to_string(index=False))
print('rejected (no used CCD) transits:', int((a.n_used == 0).sum()), '; partly used:', int(((a.n_used > 0) & (a.n_used < a.n_ccd)).sum()))
print('min distance to a spike line over used transits: %.2f"; over all: %.2f"' % (
    a[a.n_used > 0].min_dist_to_spike_line_arcsec.min(), a.min_dist_to_spike_line_arcsec.min()))
# normalised transit residuals
u = a[a.n_used > 0]
z = u.res_wmean / u.res_wmean_err
print('transit-mean residual chi2/N = %.2f (N=%d); max |z| = %.2f' % (np.mean(z ** 2), len(z), np.abs(z).max()))
near = u.min_dist_to_spike_line_arcsec < 5
print('transits within 5" of a spike line: N=%d, mean z=%.2f, chi2/N=%.2f' % (near.sum(), z[near].mean(), np.mean(z[near] ** 2)))
# residual vs signed AL direction to Alcor: does the source shift toward Alcor along scan?
sgn = np.sign(u.alcor_al_arcsec)
wm = np.sum(z * sgn / u.res_wmean_err) / np.sum(1 / u.res_wmean_err ** 2)
print('weighted mean of residual*sign(AL offset of Alcor) = %.3f +- %.3f mas (positive = shifted toward Alcor)' % (
    np.sum(u.res_wmean * sgn / u.res_wmean_err ** 2) / np.sum(1 / u.res_wmean_err ** 2), 1 / np.sqrt(np.sum(1 / u.res_wmean_err ** 2))))
# nuisance fits on CCD level
G = c[c.good].merge(a[['transit_id', 'alcor_al_arcsec', 'alcor_ac_arcsec', 'min_dist_to_spike_line_arcsec']], on='transit_id')
eps = None
W = None
def fit(extra_cols, label):
    s, co = np.sin(np.radians(G.theta)), np.cos(np.radians(G.theta))
    A = np.c_[s, co, G.f_al, s * G.t, co * G.t] if not extra_cols else np.c_[s, co, G.f_al, s * G.t, co * G.t, np.column_stack(extra_cols)]
    y = G.w.values + G.cf.values * (NU - nu_used)
    Wt = G.wt.values
    N = A.T @ (A * Wt[:, None]); cov = np.linalg.inv(N); p = cov @ (A.T @ (Wt * y))
    res = y - A @ p; chi2 = np.sum(Wt * res ** 2); dof = len(y) - A.shape[1]; e = np.sqrt(np.diag(cov))
    o = dict(subset=label, n_transits=G.transit_id.nunique(), n_ccd=len(G), plx=p[2], plx_err=e[2], pmra=p[3], pmra_err=e[3],
             pmdec=p[4], pmdec_err=e[4], uwe=np.sqrt(chi2 / dof))
    if extra_cols: o.update({f'nuis{i}': p[5 + i] for i in range(len(extra_cols))}); o.update({f'nuis{i}_err': e[5 + i] for i in range(len(extra_cols))})
    return o
rows = [fit([], 'baseline_5p')]
sg = np.sign(G.alcor_al_arcsec.values)
rows.append(fit([sg], 'plus_pull_toward_Alcor_sign(AL offset)'))
rows.append(fit([sg / np.maximum(np.abs(G.alcor_al_arcsec.values), 1.0)], 'plus_pull_sign/|AL offset|'))
rows.append(fit([sg * (G.min_dist_to_spike_line_arcsec.values < 5)], 'plus_pull_only_within_5as_of_spike'))
for nm, col in [('AC', G.alcor_ac_arcsec.values), ('AL', G.alcor_al_arcsec.values)]:
    m = (np.abs(col) < 5) * 1.0
    if m.sum() > 0: rows.append(fit([m * np.sign(G.alcor_al_arcsec.values + 1e-9), m], f'plus_signed_and_constant_offset_when_|Alcor_{nm}|<5as'))
    else: print(f'no used CCD obs with |Alcor {nm} offset| < 5as; term not fitted')
r = pd.DataFrame(rows); r.insert(0, 'source_id', sid)
r.to_csv(f'{out}/nuisance_fits_{sid}.csv', index=False)
print(r.round(3).to_string(index=False))
