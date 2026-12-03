import sys, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from astropy.io import fits; from astropy.wcs import WCS; import warnings; warnings.filterwarnings('ignore')
F, R, out = sys.argv[1:4]
C = (201.30739, 54.98783); cd = np.cos(np.radians(C[1]))
marks = dict(ctrl=(0.85, 32.83, 111.4, -6.9), c21=(-10.08, 18.61, 110.6, -8.2), c27=(-23.20, 14.63, 105.9, -49.1))
files = [(f'{F}/dl/img/alcor_{b}_e3.fits', b, yr) for b, yr in [('J15', 2015.048), ('J17', 2017.47), ('K19', 2019.455), ('H23', 2023.367)]]
files += [(f'{R}/ls_dr10_z_alcor_150as.fits', 'LS z', 2017.0)]
fig, ax = plt.subplots(1, 5, figsize=(22, 4.8))
for a, (fn, b, yr) in zip(ax, files):
    h = fits.open(fn); hd = h[1] if (len(h) > 1 and h[1].data is not None) else h[0]
    im = hd.data.astype(float); 
    if im.ndim > 2: im = im[0]
    w = WCS(hd.header).celestial
    # local grid in arcsec around Alcor at this epoch's Alcor pos
    ax_ = np.arange(-60, 60.01, 0.4); X, Y = np.meshgrid(ax_, ax_)
    ra = C[0] + (X)/3600/cd; de = C[1] + Y/3600
    px, py = w.world_to_pixel_values(ra, de)
    from scipy.ndimage import map_coordinates
    s = map_coordinates(im, [py, px], order=1, cval=np.nan)
    from scipy.ndimage import median_filter
    bg = np.nanmedian(s); sd = 1.4826*np.nanmedian(np.abs(s-bg))
    a.imshow(s, origin='lower', extent=(-60, 60, -60, 60), cmap='gray_r', vmin=bg-2*sd, vmax=bg+15*sd)
    a.invert_xaxis()
    for k, (x, y, mx, my) in marks.items():
        dt = yr-2015.048
        a.plot(x+mx*dt/1000, y+my*dt/1000, 'o', mfc='none', mec='r', ms=16); a.text(x-3, y+3, k, color='r')
    a.set_title(b); a.set_xlabel('E <- dRA* (") '); a.set_ylabel('dDec (")')
plt.tight_layout(); plt.savefig(out, dpi=90)
