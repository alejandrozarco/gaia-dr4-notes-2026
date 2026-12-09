import sys, os, glob, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
os.makedirs(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'figs/diag_ps1'), exist_ok=True)
from astropy.io import fits; from astropy.wcs import WCS
import meas as M, run_img as RI, common_drv as C
W = M.W; rows = []
cat = pd.read_csv(os.path.join(W, 'raw/q/ps1_dr2_mean_8arcmin.csv'))
for p in sorted(glob.glob(os.path.join(W, 'raw/ps1_1600/*.fits'))):
    fn = os.path.basename(p); typ, band = fn.split('_')[0], fn.split('_')[1]
    h = fits.open(p); hd = h[0].header; img = h[0].data.astype(float); wcs = WCS(hd)
    if 'BSOFTEN' in hd:  # asinh-compressed stack
        a = 2.5 / np.log(10); x = img / a; img = hd['BOFFSET'] + hd['BSOFTEN'] * 2 * np.sinh(x)
    mjd = hd.get('MJD-OBS'); sat = hd.get('CELL.SATURATION', None)
    try:
        out, ctx = RI.measure(img, wcs, mjd, sig0=1.9, satlevel=sat, sat_grow=4, gmin=14.5, gmax=21, alc_mask_arcsec=8.0)
    except Exception as e:
        out, ctx = dict(mjd=mjd, status='error ' + repr(e)[:80]), None
    out.update(survey='PS1', band=band, type=typ, file=fn, exptime=hd.get('EXPTIME'), fpa_zp=hd.get('FPA.ZP'))
    if ctx is not None:
        R = ctx['sol']['refs']; col = f'{band}MeanPSFMag'
        mags = np.full(len(R), np.nan)
        for i, s in R.iterrows():
            d = np.hypot((cat.raMean - s.ra_ep) * np.cos(np.radians(55)), cat.decMean - s.dec_ep) * 3600; j = np.argmin(d)
            if d[j] < 1.0 and 14.5 < cat[col].iloc[j] < 21.5: mags[i] = cat[col].iloc[j]
        zp, ezp, nzp = RI.calib_zp(R, mags); out.update(zp=zp, ezp=ezp, nzp=nzp)
        C.stamp_png(os.path.join(W, f'figs/diag_ps1/{fn[:-5]}.png'), ctx, f'PS1 {fn} MJD {mjd:.4f}')
    rows.append(out)
    print(fn[:40], out.get('status'), out.get('n_ref'), out.get('ref_rms_mas', np.nan), round(out.get('fwhm_arcsec', 0), 2), round(out.get('mask_frac_3as', -1), 2),
          {k: round(float(out.get(k, np.nan)), 1) for k in ['A_flux', 'A_eflux', 'A_mirror_sd', 'B_flux', 'B_eflux', 'A_dxi_mas', 'A_deta_mas', 'B_dxi_mas', 'B_deta_mas', 'zp']}, flush=True)
    pd.DataFrame(rows).to_csv(os.path.join(W, 'out/meas_ps1.csv'), index=False)
