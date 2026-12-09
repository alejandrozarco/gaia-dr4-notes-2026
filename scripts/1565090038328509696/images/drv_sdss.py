import sys, os, glob, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from astropy.io import fits; from astropy.wcs import WCS
import meas as M, run_img as RI, common_drv as C
W = M.W; rows = []
st = pd.read_csv(os.path.join(W, 'raw/q/sdss_stars_8arcmin.csv'), skiprows=1)
for p in sorted(glob.glob(os.path.join(W, 'raw/sdss/frame-*.fits.bz2'))):
    fn = os.path.basename(p); band = fn.split('-')[1]
    h = fits.open(p); hd = h[0].header; img = h[0].data.astype(float); wcs = WCS(hd)
    mjd = hd['TAI'] / 86400.0
    sat = 0.5 * np.nanmax(img)
    out, ctx = RI.measure(img, wcs, mjd, sig0=1.5, satlevel=sat, sat_grow=4, gmin=14, gmax=21, alc_mask_arcsec=10.0)
    out.update(survey='SDSS', band=band, file=fn)
    if ctx is not None:
        R = ctx['sol']['refs']; col = f'psfMag_{band}'
        mags = np.full(len(R), np.nan)
        for i, s in R.iterrows():
            d = np.hypot((st.ra - s.ra_ep) * np.cos(np.radians(55)), st.dec - s.dec_ep) * 3600; j = np.argmin(d)
            if d[j] < 1.0 and 14.5 < st[col].iloc[j] < 21.5: mags[i] = st[col].iloc[j]
        zp, ezp, nzp = RI.calib_zp(R, mags); out.update(zp=zp, ezp=ezp, nzp=nzp)
        C.stamp_png(os.path.join(W, f'figs/diag_sdss_{fn[:-9]}.png'), ctx, f'SDSS {fn} MJD {mjd:.4f}')
    rows.append(out)
    print(fn, out.get('status'), out.get('n_ref'), round(out.get('ref_rms_mas', np.nan)), round(out.get('fwhm_arcsec', 0), 2), round(out.get('mask_frac_3as', -1), 2),
          {k: round(float(out.get(k, np.nan)), 2) for k in ['A_flux', 'A_eflux', 'A_fflux', 'A_efflux', 'A_mirror_sd', 'B_fflux', 'B_efflux', 'A_dxi_mas', 'A_deta_mas', 'B_dxi_mas', 'B_deta_mas', 'zp', 'nzp']}, flush=True)
pd.DataFrame(rows).to_csv(os.path.join(W, 'out/meas_sdss.csv'), index=False)
