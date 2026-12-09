import sys, os, glob, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from astropy.io import fits; from astropy.wcs import WCS
import meas as M, run_img as RI, common_drv as C
W = M.W; rows = []
tm = pd.read_csv(os.path.join(W, 'data/twomass_psc_10arcmin_copy.csv'))
for p in sorted(glob.glob(os.path.join(W, 'raw/uhs_local/*.fits'))):
    fn = os.path.basename(p); h = fits.open(p); band = h[0].header['FILTER'].strip(); mjd = h[0].header['MJD-OBS']
    hd = h[1].header; img = h[1].data.astype(float); wcs = WCS(hd)
    sig0 = hd.get('SEEING', 2.5) / 2.355
    out, ctx = RI.measure(img, wcs, mjd, sig0=sig0, gmin=14, gmax=20.5, alc_mask_arcsec=8.0)
    out.update(survey='UHS', band=band, file=fn, magzpt=hd.get('MAGZPT'))
    if ctx is not None:
        R = ctx['sol']['refs']; col = {'J': 'j_m', 'H': 'h_m', 'K': 'k_m'}[band]; bi = 'JHK'.index(band)
        mags = np.full(len(R), np.nan)
        for i, s in R.iterrows():
            d = np.hypot((tm.ra - s.ra_ep) * np.cos(np.radians(55)), tm.dec - s.dec_ep) * 3600; j = np.argmin(d)
            if d[j] < 1.0 and tm.ph_qual.iloc[j][bi] in 'AB': mags[i] = tm[col].iloc[j]
        zp, ezp, nzp = RI.calib_zp(R, mags); out.update(zp=zp, ezp=ezp, nzp=nzp)
        C.stamp_png(os.path.join(W, f'figs/diag_uhs_{fn[:-5]}.png'), ctx, f'UHS {fn} MJD {mjd:.3f}')
    rows.append(out)
    print(fn, out.get('status'), out.get('n_ref'), round(out.get('ref_rms_mas', np.nan)), round(out.get('pixscale', 0), 3), round(out.get('fwhm_arcsec', 0), 2),
          {k: round(float(out.get(k, np.nan)), 1) for k in ['A_flux', 'A_eflux', 'A_mirror_sd', 'B_flux', 'B_eflux', 'A_dxi_mas', 'A_deta_mas', 'B_dxi_mas', 'B_deta_mas', 'A_epos', 'zp', 'nzp']}, flush=True)
pd.DataFrame(rows).to_csv(os.path.join(W, 'out/meas_uhs.csv'), index=False)
