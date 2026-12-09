import sys, os, glob, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from astropy.io import fits; from astropy.wcs import WCS
import meas as M, run_img as RI, common_drv as C
W = M.W; rows = []
tm = pd.read_csv(os.path.join(W, 'data/twomass_psc_10arcmin_copy.csv'))
dates = {'0410': (2451271.8299 - 2400000.5), '0360': None, '0430': None}
for p in sorted(glob.glob(os.path.join(W, 'raw/2mass/*_cut15.fits'))):
    fn = os.path.basename(p); band = fn[0]; scan = fn[2:6]
    h = fits.open(p)[0]; hd = h.header
    # observation time: ORDATE/UT from header
    import datetime
    tb = [l.split() for l in open(os.path.join(W, 'raw/q/2mass_ibe_full.tbl')).read().splitlines() if not l[:1] in '\\|']
    ut = {r[3].split('.')[0]: (r[8], r[9]) for r in tb}[fn.replace('_cut15.fits', '')]
    t = datetime.datetime.strptime(('20' if ut[0][0] == '0' else '19') + ut[0] + ' ' + ut[1], '%Y%m%d %H:%M:%S.%f')
    from astropy.time import Time
    mjd = Time(t).mjd
    img = h.data.astype(float); wcs = WCS(hd)
    out, ctx = RI.measure(img, wcs, mjd, sig0=1.2, satlevel=None, gmin=12.5, gmax=19.5, det_rad_arcsec=2.5)
    out.update(survey='2MASS', band={'j': 'J', 'h': 'H', 'k': 'Ks'}[band], file=fn, magzp=hd.get('MAGZP'))
    if ctx is not None:
        R = ctx['sol']['refs']
        # match to 2MASS PSC for zero point (within 1.5")
        col = {'j': 'j_m', 'h': 'h_m', 'k': 'k_m'}[band]
        mags = np.full(len(R), np.nan)
        for i, s in R.iterrows():
            d = np.hypot((tm.ra - s.ra_ep) * np.cos(np.radians(55)), tm.dec - s.dec_ep) * 3600
            j = np.argmin(d)
            if d[j] < 1.5 and tm.ph_qual.iloc[j][['j', 'h', 'k'].index(band)] in 'AB': mags[i] = tm[col].iloc[j]
        zp, ezp, nzp = RI.calib_zp(R, mags); out.update(zp=zp, ezp=ezp, nzp=nzp)
        C.stamp_png(os.path.join(W, f'figs/diag_2mass_{fn[:-5]}.png'), ctx, f'2MASS {fn} MJD {mjd:.3f}')
    rows.append(out); print(fn, out.get('status'), out.get('n_ref'), round(out.get('ref_rms_mas', np.nan)),
                           {k: round(out.get(k, np.nan), 1) for k in ['A_flux', 'A_eflux', 'A_fflux', 'A_mirror_sd', 'B_fflux', 'B_efflux', 'B_mirror_sd', 'A_dxi_mas', 'A_deta_mas', 'B_dxi_mas', 'B_deta_mas']}, flush=True)
pd.DataFrame(rows).to_csv(os.path.join(W, 'out/meas_2mass15.csv'), index=False)
