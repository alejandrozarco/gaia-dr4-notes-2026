"""DSS plates and ZTF images (same method)."""
import sys, os, glob, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from astropy.io import fits; from astropy.wcs import WCS; from astropy.time import Time
import meas as M, run_img as RI, common_drv as C
W = M.W; rows = []
cat = pd.read_csv(os.path.join(W, 'raw/q/ps1_dr2_mean_8arcmin.csv'))
os.makedirs(os.path.join(W, 'figs/diag_misc'), exist_ok=True)
files = sorted(glob.glob(os.path.join(W, 'raw/dss/*.fits'))) + sorted(glob.glob(os.path.join(W, 'raw/ztf/*.fits')))
for p in files:
    fn = os.path.basename(p); h = fits.open(p)[0]; hd = h.header; img = h.data.astype(float); wcs = WCS(hd)
    if 'dss' in p:
        d = hd['DATE-OBS']; hh, mm = int(d[11:13]), int(d[14:16]); t = Time(d[:10]).mjd + (hh + mm / 60) / 24
        survey, band, sig0, calcol, sat = 'DSS', {'poss2ukstu_ir': 'POSS-II IR (RG9)', 'poss2ukstu_red': 'POSS-II R', 'poss1_red': 'POSS-I E'}[fn[:-5]], 1.3, 'iMeanPSFMag', None
        gmin, gmax = 12.5, 20.0
    else:
        if fn.startswith('ref'):
            t = 0.5 * (Time(hd['STARTOBS'] if 'STARTOBS' in hd else '2019-01-01').mjd + Time(hd.get('ENDOBS', '2023-01-01')).mjd) if 'STARTOBS' in hd else np.nan
            if not np.isfinite(t):
                t = Time(hd.get('DATE-OBS', '2021-01-01')).mjd
        else: t = hd['OBSMJD'] if 'OBSMJD' in hd else Time(hd['DATE-OBS']).mjd
        fc = hd.get('FILTER', fn.split('_')[3]).strip()
        band = {'ZTF_g': 'zg', 'ZTF_r': 'zr', 'ZTF_i': 'zi'}.get(fc, fc)
        survey, sig0, sat = 'ZTF' + (' ref' if fn.startswith('ref') else ''), hd.get('SEEING', 2.0) / 2.355 if hd.get('SEEING') else 0.9, hd.get('SATURATE', None)
        calcol = {'zg': 'gMeanPSFMag', 'zr': 'rMeanPSFMag', 'zi': 'iMeanPSFMag'}.get(band, 'rMeanPSFMag'); gmin, gmax = 14, 20.5
    try:
        out, ctx = RI.measure(img, wcs, t, sig0=sig0, satlevel=sat, sat_grow=3, gmin=gmin, gmax=gmax, alc_mask_arcsec=10.0)
    except Exception as e:
        out, ctx = dict(mjd=t, status='error ' + repr(e)[:80]), None
    out.update(survey=survey, band=band, file=fn, type='ref' if fn.startswith('ref') else '')
    if ctx is not None:
        R = ctx['sol']['refs']; mags = np.full(len(R), np.nan)
        for i, s in R.iterrows():
            dd = np.hypot((cat.raMean - s.ra_ep) * np.cos(np.radians(55)), cat.decMean - s.dec_ep) * 3600; j = np.argmin(dd)
            if dd[j] < 1.5 and 14 < cat[calcol].iloc[j] < 21.5: mags[i] = cat[calcol].iloc[j]
        zp, ezp, nzp = RI.calib_zp(R, mags); out.update(zp=zp, ezp=ezp, nzp=nzp)
        C.stamp_png(os.path.join(W, f'figs/diag_misc/{fn[:-5]}.png'), ctx, f'{survey} {band} {fn} MJD {t:.2f}')
    rows.append(out)
    print(fn[:45], out.get('status'), out.get('n_ref'), out.get('ref_rms_mas'), {k: (round(float(out[k]), 1) if k in out and out[k] is not None else None) for k in ['A_flux', 'A_eflux', 'A_mirror_sd', 'B_flux', 'B_eflux', 'A_dxi_mas', 'A_deta_mas', 'B_dxi_mas', 'B_deta_mas', 'zp']}, flush=True)
    pd.DataFrame(rows).to_csv(os.path.join(W, 'out/meas_misc.csv'), index=False)
