"""5-sigma point-source limits (2"-diameter aperture, calibrated to UHS aperMag3) vs separation from host. usage: limits.py F tag"""
import sys, numpy as np, pandas as pd
from astropy.io import fits; from astropy.wcs import WCS; import warnings; warnings.filterwarnings('ignore')
from scipy.ndimage import median_filter, generic_filter, uniform_filter
F, T = sys.argv[1:3]
C = dict(alcor=(201.30739, 54.98783), mizar=(200.98246, 54.92525))[T]; idir = dict(alcor='img', mizar='img_mizar')[T]
ims = dict(alcor=[('J15', 8360775), ('J17', None), ('K19', 11107736), ('H23', 13251488)], mizar=[('J15', 8360769), ('K19', 11107730), ('H23', 13251482)])[T]
det = pd.read_csv(f'{F}/dl/wsa/det_{T}_6p6am.csv')
g = pd.read_csv(f'{F}/dl/cat/gaia_{T}_7p8am.csv')
ann = [(5, 10), (10, 20), (20, 40), (40, 90), (90, 180), (180, 360)]
rap = 2.5  # px = 1.0"
yy, xx = np.mgrid[-4:5, -4:5]; kern = (np.hypot(xx, yy) <= rap).astype(float); npix = kern.sum()
out = []
for b, mf in ims:
    h = fits.open(f'{F}/dl/{idir}/{T}_{b}_e3.fits')[1]; im = h.data.astype(float); w = WCS(h.header); ny, nx = im.shape
    bgm = median_filter(im, size=15)
    res = im - bgm
    apsum = uniform_filter(res, size=1)  # placeholder
    from scipy.signal import fftconvolve
    apsum = fftconvolve(res, kern, mode='same')
    # source mask: all catalogue detections and Gaia sources within frame (r=3")
    mask = np.zeros_like(im, bool)
    allx, ally = w.world_to_pixel_values(np.r_[det.ra.values, g.ra.values], np.r_[det.dec.values, g.dec.values])
    Y, X = np.mgrid[0:ny, 0:nx]
    for x0, y0 in zip(allx, ally):
        if -8 < x0 < nx+8 and -8 < y0 < ny+8:
            i0, i1, j0, j1 = int(max(y0-8, 0)), int(min(y0+9, ny)), int(max(x0-8, 0)), int(min(x0+9, nx))
            mask[i0:i1, j0:j1] |= np.hypot(X[i0:i1, j0:j1]-x0, Y[i0:i1, j0:j1]-y0) < 7.5
    # zero point: catalogue stars of this multiframe vs aperture sum on 'res'-free image (local annulus bg)
    if mf is None:  # J17 not catalogued: calibrate on J15 catalogue magnitudes (same band)
        cat = det[det.multiframeID == 8360775]
    else:
        cat = det[(det.multiframeID == mf) & (det.extNum == 3)]
    cat = cat[(cat['class'] == -1) & (cat.ppErrBits == 0) & (cat.aperMag3 > 13) & (cat.aperMag3 < 17.5)]
    cx, cy = w.world_to_pixel_values(cat.ra.values, cat.dec.values)
    zp = []
    for x0, y0, m in zip(cx, cy, cat.aperMag3.values):
        ix, iy = int(round(x0)), int(round(y0))
        if 15 < ix < nx-15 and 15 < iy < ny-15:
            s = im[iy-15:iy+16, ix-15:ix+16]; r = np.hypot(*np.mgrid[-15:16, -15:16]+np.array([iy-y0, ix-x0])[:, None, None])
            f = (s[r <= rap] - np.median(s[(r > 8) & (r < 14)])).sum()
            if f > 0: zp.append(m + 2.5*np.log10(f))
    zp = np.median(zp); 
    # noise: correlated-noise factor from random apertures in clean sky far from host
    sx, sy = map(float, w.world_to_pixel_values(*C)); R = np.hypot(X-sx, Y-sy)*0.4
    pixrms = 1.4826*generic_filter(np.where(mask, np.nan, res)[::3, ::3], lambda v: np.nanmedian(np.abs(v-np.nanmedian(v))) if np.isfinite(v).sum() > 10 else np.nan, size=9)
    pixrms = np.repeat(np.repeat(pixrms, 3, 0), 3, 1)[:ny, :nx]
    clean = (~mask) & (R > 200) & np.isfinite(pixrms)
    rnd = np.random.default_rng(1); pick = rnd.choice(np.flatnonzero(clean), 4000)
    corr = (1.4826*np.median(np.abs(apsum.flat[pick]-np.median(apsum.flat[pick])))) / (np.median(pixrms.flat[pick])*np.sqrt(npix))
    sig_ap = pixrms*np.sqrt(npix)*corr
    lim = zp - 2.5*np.log10(5*sig_ap)
    sat = (im > 0.6*np.nanmax(im))  # crude saturation proxy
    for a0, a1 in ann:
        sel = (R >= a0) & (R < a1)
        full = np.pi*(a1**2-a0**2)/0.16
        L = lim[sel & ~mask & np.isfinite(lim)]
        out.append(dict(target=T, band=b, ann=f'{a0}-{a1}"', cover=round(sel.sum()/full, 2), lim_med=np.round(np.median(L), 2) if L.size else np.nan,
                        lim_p20=np.round(np.percentile(L, 20), 2) if L.size else np.nan, lim_p80=np.round(np.percentile(L, 80), 2) if L.size else np.nan, zp=round(zp, 3), corr=round(corr, 2)))
    np.save(f'{F}/dl/{T}_{b}_lim5map.npy', lim.astype(np.float32))
O = pd.DataFrame(out); pd.set_option('display.width', 200); print(O.to_string()); O.to_csv(f'{F}/{T}_limits_5sigma.csv', index=False)
