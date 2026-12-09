"""Combine per-image measurements, apply the pre-registered detection rule, average per night, fit pm (+parallax).
Writes out/epochs.csv, out/epochs_night.csv, out/pm_fits.csv, out/decision.txt"""
import sys, os, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import meas as M
W = M.W; O = os.path.join(W, 'out')
frames = []
for f, det_r in [('meas_2mass15.csv', 2500), ('meas_sdss.csv', 1500), ('meas_ps1.csv', 1500), ('meas_uhs.csv', 1500), ('meas_wise.csv', 2500), ('meas_misc.csv', 2500)]:
    p = os.path.join(O, f)
    if not os.path.exists(p): print('missing', f); continue
    d = pd.read_csv(p); d['det_r'] = det_r; d['src_file'] = f; frames.append(d)
D = pd.concat(frames, ignore_index=True)
D = D[D.status == 'measured'].copy()
if 'type' not in D: D['type'] = ''
D['type'] = D['type'].fillna('')
halo = D.A_mirror_sd.fillna(0)
D['snA'] = D.A_flux / np.hypot(D.A_eflux, halo); D['snB'] = D.B_flux / np.hypot(D.B_eflux, halo)
D['offA'] = np.hypot(D.A_dxi_mas, D.A_deta_mas); D['offB'] = np.hypot(D.B_dxi_mas, D.B_deta_mas)
D['detected'] = (D.snA >= 5) & (D.snB >= 5) & (D.offA < D.det_r) & (D.offB < D.det_r)
# position: mean of A and B; error per axis
D['dxi'] = (D.A_dxi_mas + D.B_dxi_mas) / 2; D['deta'] = (D.A_deta_mas + D.B_deta_mas) / 2
ep = np.where(np.isfinite(D.A_epos), D.A_epos, np.nan) * 1000
D['e_xi'] = np.sqrt(ep ** 2 + ((D.A_dxi_mas - D.B_dxi_mas) / 2) ** 2)
D['e_eta'] = np.sqrt(ep ** 2 + ((D.A_deta_mas - D.B_deta_mas) / 2) ** 2)
# predicted tangent-plane position of the target and Alcor
pxi, peta = M.tan_proj(D.pred_ra.values, D.pred_dec.values)
D['xi_meas'] = pxi * 1000 + D.dxi; D['eta_meas'] = peta * 1000 + D.deta   # mas about Gaia 2017.5 position
D['ra_meas'], D['dec_meas'] = M.tan_deproj(D.xi_meas / 1000, D.eta_meas / 1000)
# photometry
D['mag'] = D.zp - 2.5 * np.log10(D.A_flux.clip(lower=1e-30))
D['emag'] = 1.0857 * np.hypot(D.A_eflux, halo) / D.A_flux.abs()
D['emag_tot'] = np.hypot(D.emag, D.ezp.fillna(0.05))
D['maglim5'] = D.zp - 2.5 * np.log10(5 * np.hypot(D.A_eflux, halo))
D['night'] = np.floor(D.mjd - 0.3).astype(int)
cols = ['survey', 'band', 'type', 'file', 'mjd', 'year', 'detected', 'snA', 'snB', 'n_ref', 'ref_rms_mas', 'fwhm_arcsec', 'mask_frac_3as',
        'ra_meas', 'dec_meas', 'dxi', 'deta', 'e_xi', 'e_eta', 'A_dxi_mas', 'A_deta_mas', 'B_dxi_mas', 'B_deta_mas', 'mag', 'emag', 'emag_tot', 'maglim5', 'zp', 'ezp', 'nzp',
        'A_flux', 'A_eflux', 'A_mirror_sd', 'B_flux', 'B_eflux', 'pred_ra', 'pred_dec', 'alc_ra', 'alc_dec']
D[cols].sort_values('mjd').to_csv(os.path.join(O, 'epochs.csv'), index=False)

# astrometric set: detected, not stacks (mixed epochs), not WISE (halo-limited; separate)
A = D[D.detected & (D.type != 'stack') & (D.survey != 'WISE')].copy()
rows = []
for (sv, n), g in A.groupby(['survey', 'night']):
    w1, w2 = 1 / g.e_xi ** 2, 1 / g.e_eta ** 2
    x = np.sum(w1 * g.xi_meas) / w1.sum(); y = np.sum(w2 * g.eta_meas) / w2.sum()
    ex = 1 / np.sqrt(w1.sum()); ey = 1 / np.sqrt(w2.sum())
    if len(g) > 1:   # inflate by scatter
        ex = max(ex, np.std(g.xi_meas, ddof=1) / np.sqrt(len(g))); ey = max(ey, np.std(g.eta_meas, ddof=1) / np.sqrt(len(g)))
    mjd = np.average(g.mjd, weights=w1)
    rows.append(dict(survey=sv, night=n, mjd=mjd, year=M.mjd2yr(mjd), n=len(g), bands=''.join(sorted(set(g.band))), xi=x, eta=y, e_xi=ex, e_eta=ey))
N = pd.DataFrame(rows).sort_values('mjd').reset_index(drop=True)
fa, fd = M.plx_factors(M.TGT['ra'], M.TGT['dec'], N.mjd.values); N['fa'] = fa; N['fd'] = fd
N.to_csv(os.path.join(O, 'epochs_night.csv'), index=False)

T0 = 2010.0
def fit(N, plx=None, add_gaia=False):
    t = N.year.values - T0; ny = len(N)
    # unknowns: xi0, eta0, pmra, pmdec, (plx)
    rowsA, b, s = [], [], []
    for k in range(ny):
        r1 = [1, 0, t[k], 0]; r2 = [0, 1, 0, t[k]]
        if plx is None: r1.append(N.fa[k]); r2.append(N.fd[k]); bx, by = N.xi[k], N.eta[k]
        else: bx, by = N.xi[k] - plx * N.fa[k], N.eta[k] - plx * N.fd[k]
        rowsA += [r1, r2]; b += [bx, by]; s += [N.e_xi[k], N.e_eta[k]]
    if add_gaia:   # Gaia DR4 2017.5 barycentric position = (0,0) at t=7.5 with 0.14/0.15 mas
        r1 = [1, 0, 2017.5 - T0, 0]; r2 = [0, 1, 0, 2017.5 - T0]
        if plx is None: r1.append(0); r2.append(0)
        rowsA += [r1, r2]; b += [0.0, 0.0]; s += [0.14, 0.15]
    Am = np.array(rowsA, float); b = np.array(b); s = np.array(s)
    Aw = Am / s[:, None]; bw = b / s
    p, *_ = np.linalg.lstsq(Aw, bw, rcond=None); cov = np.linalg.inv(Aw.T @ Aw)
    res = (Am @ p - b) / s; chi2 = float(res @ res); dof = len(b) - len(p)
    scale = max(np.sqrt(chi2 / dof), 1.0) if dof > 0 else 1.0
    return p, cov * scale ** 2, chi2, dof, scale

def chi2_vs(p, cov, ref):
    d = p[2:4] - np.array(ref); C = cov[2:4, 2:4]; return float(d @ np.linalg.solve(C, d))

refs = {'Alcor_DR4': (112.6136, -31.1903), 'zero': (0.0, 0.0), 'Gaia_DR4_target': (114.5537, -11.6060)}
# Alcor alternatives from the note's file 06 (read, not hard-coded)
try:
    f06 = pd.read_csv(os.path.join(W, 'data', '06_relative_motion_vs_alcor.csv'))  # copy of data file 06 in the work folder
except Exception: f06 = None
if f06 is not None:
    for _, r in f06.iterrows():
        nm = r.reference.split('(')[0].strip().replace(' ', '_')
        refs[nm] = (M.TGT['pmra'] - r.dpmra, M.TGT['pmdec'] - r.dpmdec)
# post hoc (labelled): drop nights whose residual from the primary fit exceeds 3 sigma (scaled errors)
Sall = N[N.survey.isin(['2MASS', 'SDSS', 'PS1', 'UHS'])].reset_index(drop=True)
p0, c0, _, _, sc0 = fit(Sall, plx=M.TGT['plx'])
t = Sall.year.values - T0
rx = (Sall.xi - (p0[0] + p0[2] * t + M.TGT['plx'] * Sall.fa)) / (Sall.e_xi * sc0); ry = (Sall.eta - (p0[1] + p0[3] * t + M.TGT['plx'] * Sall.fd)) / (Sall.e_eta * sc0)
keep = (np.abs(rx) < 3) & (np.abs(ry) < 3)
print('post hoc clip drops:', Sall[~keep][['survey', 'year', 'bands']].to_dict('records'))
N['clipkeep'] = False; N.loc[N.survey.isin(['2MASS', 'SDSS', 'PS1', 'UHS']), 'clipkeep'] = keep.values
out = []
for label, sel in [('POST HOC: primary set minus >3-sigma nights', N.clipkeep.astype(bool)),('this lane images: 2MASS+SDSS+PS1 warps+UHS', N.survey.isin(['2MASS', 'SDSS', 'PS1', 'UHS'])),
                   ('without 2MASS (2002-2023)', N.survey.isin(['SDSS', 'PS1', 'UHS'])),
                   ('2MASS + UHS only (1999-2023)', N.survey.isin(['2MASS', 'UHS'])),
                   ('2MASS + SDSS only (1999-2002)', N.survey.isin(['2MASS', 'SDSS']))]:
    S = N[sel].reset_index(drop=True)
    if len(S) < 3: continue
    for plx_mode in ['fixed 40.66', 'free']:
        for g in [False, True]:
            p, cov, chi2, dof, sc = fit(S, plx=M.TGT['plx'] if plx_mode.startswith('fixed') else None, add_gaia=g)
            e = np.sqrt(np.diag(cov))
            r = dict(dataset=label + (' + Gaia DR4 position' if g else ''), plx_mode=plx_mode, n_epochs=len(S), span_yr=S.year.max() - S.year.min(),
                     first=S.year.min(), last=S.year.max(), pmra=p[2], e_pmra=e[2], pmdec=p[3], e_pmdec=e[3],
                     plx=(p[4] if plx_mode == 'free' else M.TGT['plx']), e_plx=(e[4] if plx_mode == 'free' else 0), chi2=chi2, dof=dof, err_scale=sc)
            for k, v in refs.items(): r[f'chi2_vs_{k}'] = chi2_vs(p, cov, v)
            r['rel_pmra_vs_AlcorDR4'] = p[2] - refs['Alcor_DR4'][0]; r['rel_pmdec_vs_AlcorDR4'] = p[3] - refs['Alcor_DR4'][1]
            out.append(r)
F = pd.DataFrame(out); F.to_csv(os.path.join(O, 'pm_fits.csv'), index=False)
pd.set_option('display.width', 250)
print(N[['survey', 'year', 'n', 'bands', 'xi', 'eta', 'e_xi', 'e_eta']].round(3).to_string())
print(F[['dataset', 'plx_mode', 'n_epochs', 'span_yr', 'pmra', 'e_pmra', 'pmdec', 'e_pmdec', 'plx', 'e_plx', 'chi2', 'dof', 'err_scale'] + [c for c in F.columns if c.startswith('chi2_vs')]].round(1).to_string())
print(refs)
