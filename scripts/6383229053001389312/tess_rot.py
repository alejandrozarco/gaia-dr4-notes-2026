"""tess_rot.py - Lomb-Scargle of per-sector PDCSAP (flare-clipped, no detrending) for TIC 318606698: rotation / spot signal check."""
import sys, glob, numpy as np
from astropy.io import fits; from astropy.timeseries import LombScargle
D = sys.argv[1]
for f in sorted(glob.glob(f'{D}/data/tess_raw/*_lc.fits')):
    h = fits.open(f); d = h[1].data; m = (d['QUALITY'] == 0) & np.isfinite(d['PDCSAP_FLUX'])
    t, fl = d['TIME'][m], d['PDCSAP_FLUX'][m]/np.nanmedian(d['PDCSAP_FLUX'][m]); k = fl < np.percentile(fl, 99)
    fr, pw = LombScargle(t[k], fl[k]).autopower(minimum_frequency=1/14, maximum_frequency=10, samples_per_peak=20)
    i = np.argmax(pw); amp = np.percentile(fl[k], 95) - np.percentile(fl[k], 5)
    print(f'S{h[0].header["SECTOR"]}: best P {1/fr[i]:.3f} d power {pw[i]:.3f}; 5-95% range {amp*1e3:.1f} ppt')
