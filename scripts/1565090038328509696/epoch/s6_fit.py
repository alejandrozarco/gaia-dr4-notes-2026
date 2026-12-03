"""Refit DR4 astrometry from EPOCH_ASTROMETRY (DATAMODEL_GAIA votable) and test subsets.
usage: python -I s6_fit.py <dl_dir> <out_dir> <source_id> [--alcor]
Model per CCD (Gaia DR4 datamodel doc: dw/dra* = sin(theta), dw/ddec = cos(theta), dw/dplx = parallax_factor_al,
dw/dnu_eff = -colour_factor_al):
  w = sin(th)*(da + pma*t) + cos(th)*(dd + pmd*t) + plx*f_al - cf_al*(nu - nu_used)
t = (obs_time_tcb + obs_time_bary_corr)[ns since J2010.0 TCB] in Julian yr minus 7.5 (ref epoch 2017.5).
weights 1/(centroid_pos_error_al^2 + agis_source_excess_noise^2) (as stated in the datamodel).
"""
import sys, numpy as np, pandas as pd
from astropy.io.votable import parse_single_table

dl, out, sid = sys.argv[1], sys.argv[2], sys.argv[3]
alcor = '--alcor' in sys.argv
ref = pd.read_csv(f'{dl}/gaia_source_ref.csv').set_index('source_id').loc[int(sid)]
tab = parse_single_table(f'{dl}/EPOCH_ASTROMETRY_DR4_{sid}.xml').to_table()
assert all(int(x) == int(sid) for x in tab['source_id'])
eps = float(tab['agis_source_excess_noise'][0]); nu_used = float(tab['nu_eff_used_in_astrometry'][0])
ra0, dec0 = float(tab['ra0'][0]), float(tab['dec0'][0])
YR = 365.25 * 86400e9

rows = []
for r in tab:
    F = lambda x: np.ma.filled(np.ma.asarray(x).astype('float64'), np.nan)
    tt = F(r['obs_time_tcb']); th = F(r['scan_pos_angle'])
    w = F(r['centroid_pos_al']); sw = F(r['centroid_pos_error_al'])
    used = np.ma.filled(np.ma.asarray(r['used_by_agis_al']), False); cf = F(r['colour_factor_al'])
    for k in range(len(w)):
        rows.append(dict(transit_id=int(r['transit_id']), ccd=k, t=(tt[k] + float(r['obs_time_bary_corr'])) / YR - 7.5,
                         theta=th[k], f_al=float(r['parallax_factor_al']), cf=cf[k] if k < len(cf) else np.nan,
                         w=w[k], sw=sw[k], used=bool(used[k]) if k < len(used) else False,
                         blended=bool(r['blended']), multipeak=bool(r['multipeak']),
                         tproc=int(r['transit_proc_flags']), tacq=int(r['transit_acq_flags'])))
c = pd.DataFrame(rows)
c['fov'] = 1 + ((c.transit_id.values.astype(np.int64) >> 15) & 3)
good = c.used & np.isfinite(c.w) & np.isfinite(c.sw) & np.isfinite(c.theta)
print(f'{sid}: transits {tab["transit_id"].size}, CCD rows {len(c)}, used_by_agis_al {int(c.used.sum())}, good {int(good.sum())};'
      f' catalogue n_good_obs_al {int(ref.astrometric_n_good_obs_al)}, matched transits {int(ref.astrometric_matched_transits)};'
      f' excess_noise(unscaled) {eps:.3f} mas, nu_used {nu_used:.4f}, ra0 {ra0:.8f} dec0 {dec0:.8f}')
c['wt'] = 1 / (c.sw ** 2 + eps ** 2)

NAMES = ['dra', 'ddec', 'plx', 'pmra', 'pmdec', 'dnu']
def design(d, six):
    s, co = np.sin(np.radians(d.theta)), np.cos(np.radians(d.theta))
    A = np.c_[s, co, d.f_al, s * d.t, co * d.t]
    if six: A = np.c_[A, -d.cf]
    return A

def fit(d, six=False, nu_fix=None):
    y = d.w.values.copy()
    if not six and nu_fix is not None: y = y + d.cf.values * (nu_fix - nu_used)
    A = design(d, six); W = d.wt.values
    N = A.T @ (A * W[:, None]); b = A.T @ (W * y)
    cov = np.linalg.inv(N); p = cov @ b
    res = y - A @ p; chi2 = float(np.sum(W * res ** 2)); dof = len(y) - A.shape[1]
    return p, cov, res, chi2, dof

def summ(label, d, nu_fix, six=False, extra=None):
    p, cov, res, chi2, dof = fit(d, six, nu_fix)
    e = np.sqrt(np.diag(cov)); uwe = np.sqrt(chi2 / dof) if dof > 0 else np.nan
    o = dict(subset=label, n_transits=d.transit_id.nunique(), n_ccd=len(d), plx=p[2], plx_err=e[2], pmra=p[3], pmra_err=e[3],
             pmdec=p[4], pmdec_err=e[4], uwe=uwe, plx_err_scaled=e[2] * max(uwe, 1), pmra_err_scaled=e[3] * max(uwe, 1),
             pmdec_err_scaled=e[4] * max(uwe, 1), dra_mas=p[0], ddec_mas=p[1])
    if six: o['nu_fit'] = nu_used + p[5]; o['nu_err'] = e[5]
    if extra: o.update(extra)
    return o, res

c['good'] = good
c.to_csv(f'{out}/per_ccd_{sid}.csv', index=False)
G = c[good].copy()
results = []
# positive control: 6p (pseudocolour free), 5p with catalogue pseudocolour, 5p with nu_used
o6, _ = summ('all_6p_nu_free', G, None, six=True); results.append(o6)
for lab, nf in [('all_5p_nu=catalogue_pseudocolour', float(ref.pseudocolour)), ('all_5p_nu=nu_used', nu_used)]:
    results.append(summ(lab, G, nf)[0])
NU = float(ref.pseudocolour)

# robust: iterative clip of CCD residuals beyond 5 sigma (sigma from weight, scaled by uwe)
R = G.copy()
for it in range(10):
    o, res = summ('x', R, NU)
    z = res * np.sqrt(R.wt.values) / max(o['uwe'], 1)
    keep = np.abs(z) < 5
    if keep.all(): break
    R = R[keep]
results.append(summ('robust_ccd_5sigma_clip', R, NU, extra=dict(note=f'{len(G)-len(R)} CCD obs clipped'))[0])

# per-transit table
o_all, res_all = summ('x', G, NU)
G['res'] = res_all
tr = G.groupby('transit_id').agg(t=('t', 'mean'), theta=('theta', 'mean'), f_al=('f_al', 'first'), fov=('fov', 'first'),
                                 n_ccd=('w', 'size'), res_wmean=('res', lambda x: np.nan), blended=('blended', 'first'),
                                 multipeak=('multipeak', 'first')).reset_index()
for i, tid in enumerate(tr.transit_id):
    s = G[G.transit_id == tid]; tr.loc[i, 'res_wmean'] = np.sum(s.res * s.wt) / np.sum(s.wt)
    tr.loc[i, 'res_wmean_err'] = 1 / np.sqrt(np.sum(s.wt))
tr['year'] = 2017.5 + tr.t
# visibility periods: gaps > 4 d
tr = tr.sort_values('t').reset_index(drop=True)
tr['vp'] = np.cumsum(np.r_[0, np.diff(tr.t.values) * 365.25 > 4.0])

# Alcor offset in the local scan frame (Alcor minus source, catalogue positions at 2017.5; relative pm ~20 mas/yr ignored)
ALC = (201.30738749, 54.98783223)
da = (ALC[0] - ref.ra) * np.cos(np.radians(ref.dec)) * 3600; dd = (ALC[1] - ref.dec) * 3600
line_pa = np.degrees(np.arctan2(-da, -dd)) % 360   # PA of source as seen from Alcor
th = np.radians(tr.theta)
tr['alcor_al_arcsec'] = da * np.sin(th) + dd * np.cos(th)          # along-scan offset w of Alcor
tr['alcor_ac_arcsec'] = -da * np.cos(th) + dd * np.sin(th)         # across-scan offset z (sign convention: z = w rotated +90 deg)
ang = np.abs(((tr.theta - line_pa) + 90) % 180 - 90)              # angle between scan direction and Alcor-source line, 0..90
tr['scan_vs_line_deg'] = ang
tr['scan_class'] = np.where(ang < 45, 'along_line', 'across_line')
# spikes: rectangular pupil -> spikes along AL and AC. AL spike passes the source if |z|small, AC spike if |w| small.
# window for G~19: 12 px AL x 12 px AC ~ 0.71" x 2.12" (half widths 0.35", 1.06")
for thr in (2.0, 5.0):
    tr[f'spike_on_{int(thr)}as'] = (np.abs(tr.alcor_ac_arcsec) < thr) | (np.abs(tr.alcor_al_arcsec) < thr)
tr.to_csv(f'{out}/per_transit_{sid}.csv', index=False)
G = G.merge(tr[['transit_id', 'scan_class', 'spike_on_2as', 'spike_on_5as', 'vp']], on='transit_id')

tmed = np.median(tr.t)
subsets = [('scan_along_line', G.scan_class == 'along_line'), ('scan_across_line', G.scan_class == 'across_line'),
           ('spike_on_2as', G.spike_on_2as), ('spike_off_2as', ~G.spike_on_2as),
           ('spike_on_5as', G.spike_on_5as), ('spike_off_5as', ~G.spike_on_5as),
           ('first_half', G.t <= tmed), ('second_half', G.t > tmed),
           ('fov1', G.fov == 1), ('fov2', G.fov == 2)]
for lab, m in subsets:
    d = G[m]
    if d.transit_id.nunique() < 6: results.append(dict(subset=lab, n_transits=d.transit_id.nunique(), n_ccd=len(d), note='too few transits, not fitted')); continue
    results.append(summ(lab, d, NU)[0])

# jackknife over visibility periods
jk = []
for v in sorted(G.vp.unique()):
    p, cov, *_ = fit(G[G.vp != v], False, NU); jk.append(p[2:5])
jk = np.array(jk); n = len(jk); m = jk.mean(0)
jse = np.sqrt((n - 1) / n * np.sum((jk - m) ** 2, 0))
results.append(dict(subset=f'jackknife_over_{n}_visibility_periods', n_transits=G.transit_id.nunique(), n_ccd=len(G),
                    plx=o_all['plx'], plx_err=jse[0], pmra=o_all['pmra'], pmra_err=jse[1], pmdec=o_all['pmdec'], pmdec_err=jse[2],
                    note=f'err = jackknife s.e.; leave-one-VP-out range plx {jk[:,0].min():.3f}..{jk[:,0].max():.3f}, '
                         f'pmra {jk[:,1].min():.3f}..{jk[:,1].max():.3f}, pmdec {jk[:,2].min():.3f}..{jk[:,2].max():.3f}'))
# jackknife over transits
jt = []
for tid in G.transit_id.unique():
    p, *_ = fit(G[G.transit_id != tid], False, NU); jt.append(p[2:5])
jt = np.array(jt); n2 = len(jt); m2 = jt.mean(0); jse2 = np.sqrt((n2 - 1) / n2 * np.sum((jt - m2) ** 2, 0))
results.append(dict(subset=f'jackknife_over_{n2}_transits', n_transits=n2, n_ccd=len(G), plx=o_all['plx'], plx_err=jse2[0],
                    pmra=o_all['pmra'], pmra_err=jse2[1], pmdec=o_all['pmdec'], pmdec_err=jse2[2],
                    note=f'leave-one-transit-out range plx {jt[:,0].min():.3f}..{jt[:,0].max():.3f}'))

res = pd.DataFrame(results)
res.insert(0, 'source_id', sid)
res.to_csv(f'{out}/subset_fits_{sid}.csv', index=False)
pd.set_option('display.width', 250); pd.set_option('display.max_columns', 30)
print('catalogue: plx %.3f +- %.3f  pmra %.3f +- %.3f  pmdec %.3f +- %.3f  pseudocolour %.3f +- %.3f' % (
    ref.parallax, ref.parallax_error, ref.pmra, ref.pmra_error, ref.pmdec, ref.pmdec_error, ref.pseudocolour, ref.pseudocolour_error))
cols = ['subset', 'n_transits', 'n_ccd', 'plx', 'plx_err', 'pmra', 'pmra_err', 'pmdec', 'pmdec_err', 'uwe']
print(res[cols + [x for x in ['nu_fit', 'nu_err', 'note'] if x in res]].round(3).to_string())
# pairwise complementary comparisons (independent subsets), using uwe-scaled errors
r = res.set_index('subset')
for a, b in [('scan_along_line', 'scan_across_line'), ('spike_on_2as', 'spike_off_2as'), ('spike_on_5as', 'spike_off_5as'),
             ('first_half', 'second_half'), ('fov1', 'fov2')]:
    if a in r.index and b in r.index and np.isfinite(r.loc[a].get('plx', np.nan)) and np.isfinite(r.loc[b].get('plx', np.nan)):
        s = '  '.join(f"{q}: {(r.loc[a,q]-r.loc[b,q]) / np.hypot(r.loc[a,q+'_err_scaled'], r.loc[b,q+'_err_scaled']):+.2f}sig"
                      for q in ['plx', 'pmra', 'pmdec'])
        print(f'diff {a} - {b}: {s}')
print('line PA (source from Alcor) %.2f deg; Alcor offset dRA* %.2f" dDec %.2f"' % (line_pa, da, dd))
print('scan classes:', tr.scan_class.value_counts().to_dict(), ' spike_on_2as:', int(tr.spike_on_2as.sum()), ' spike_on_5as:', int(tr.spike_on_5as.sum()),
      ' VPs:', tr.vp.nunique(), ' median epoch %.3f' % (2017.5 + tmed))
