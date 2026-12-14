import sys, os, glob, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from astropy.io import fits; from astropy.wcs import WCS; from astropy.table import Table
import meas as M, run_img as RI, common_drv as C
W = M.W; rows = []
for p in sorted(glob.glob(os.path.join(W, 'raw/unwise/*_img_m.fits'))):
    fn = os.path.basename(p); ver, tile, band = fn.split('_')[:3]
    h = fits.open(p)[0]; wcs0 = WCS(h.header)
    x0, y0 = wcs0.all_world2pix(201.3077, 54.9924, 0); x0, y0 = int(x0), int(y0); hw = 130
    img = h.data[y0 - hw:y0 + hw, x0 - hw:x0 + hw].astype(float); wcs = wcs0[y0 - hw:y0 + hw, x0 - hw:x0 + hw]
    # mean epoch from the frames table (frames overlapping the tile, weighted equally); fallback to nominal
    mjd = {'allwise': 55400.0}.get(ver)
    fp = os.path.join(W, f'raw/unwise/{ver}_{tile}_{band}_frames.fits')
    if os.path.exists(fp):
        t = Table.read(fp, hdu=1)
        m = np.array(t['mjd'], float); ok = np.array(t['included']).astype(bool) & (m > 50000)
        d = np.hypot((np.array(t['ra']) - 201.3079) * np.cos(np.radians(55)), np.array(t['dec']) - 54.997)
        ok &= d < 0.33; wt = np.array(t['weight'], float)[ok]
        mjd = float(np.average(m[ok], weights=wt)) if wt.sum() > 0 else float(np.median(m[ok]))
        print(fn, 'frames', ok.sum(), 'mjd range', m[ok].min(), m[ok].max())
    out, ctx = RI.measure(img, wcs, mjd, sig0=0.95, satlevel=None, gmin=13, gmax=18.5, alc_mask_arcsec=12.0)
    out.update(survey='WISE', band=band.upper(), type=f'unWISE {ver} fulldepth coadd', file=fn)
    if ctx is not None:
        # aperture correction: Gaussian-fit flux vs 5-px-radius aperture on refs (nanomaggies, Vega zp 22.5)
        R = ctx['sol']['refs']; yy, xx = np.mgrid[0:img.shape[0], 0:img.shape[1]]; ap = []
        for _, s in R[R.used].iterrows():
            rr = np.hypot(xx - s.x, yy - s.y); a = img[rr < 5].sum() - np.median(img[(rr > 7) & (rr < 10)]) * (rr < 5).sum()
            if a > 0 and s.flux > 0: ap.append(-2.5 * np.log10(a / s.flux))
        corr = float(np.median(ap)) if len(ap) >= 3 else np.nan
        # corr = m(aperture) - m(fit) < 0 when the aperture holds more flux, so mag = 22.5 - 2.5 log10(fit flux) + corr.
        # Corrected on 2026-12-14: this line read 22.5 - corr (sign error found in an independent review); the zp column of
        # meas_wise.csv was recomputed as 22.5 + corr from the stored values (the images were not re-measured).
        out.update(zp=22.5 + corr if np.isfinite(corr) else np.nan, ezp=float(1.25 * np.std(ap) / np.sqrt(len(ap))) if len(ap) > 2 else np.nan, nzp=len(ap))
        C.stamp_png(os.path.join(W, f'figs/diag_wise_{fn[:-5]}.png'), ctx, f'unWISE {fn} MJD {mjd:.1f}', half_arcsec=30)
    rows.append(out)
    print(fn, out.get('status'), out.get('n_ref'), out.get('ref_rms_mas'), {k: out.get(k) for k in ['A_flux', 'A_eflux', 'A_mirror_sd', 'B_flux', 'A_dxi_mas', 'A_deta_mas', 'B_dxi_mas', 'B_deta_mas', 'zp', 'mjd']}, flush=True)
pd.DataFrame(rows).to_csv(os.path.join(W, 'out/meas_wise.csv'), index=False)
