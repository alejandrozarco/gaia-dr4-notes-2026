"""Ghost figure, corrected: the star position is taken at each image's epoch (Gaia DR4 proper motion) and the ghost is predicted at
2.25 % of the way from the star to the image reference pixel (CRPIX). Args: faint/ folder, output png."""
import sys, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from astropy.io import fits; from astropy.wcs import WCS; import warnings; warnings.filterwarnings('ignore')
F, out = sys.argv[1:3]
STARS = dict(alcor=(201.30738749, 54.98783223, 120.21, -16.04), mizar=(200.98246193, 54.92524938, 119.01, -25.97))
EP = dict(J15=2015.05, J17=2017.47, K19=2019.45, H23=2023.37); R0 = 0.0225
cases = [('alcor', 'img', b) for b in ['J15', 'J17', 'K19', 'H23']] + [('mizar', 'img_mizar', b) for b in ['J15', 'K19', 'H23']]
fig, axs = plt.subplots(1, len(cases), figsize=(2.6*len(cases), 3.2))
for a, (star, dd, b) in zip(axs, cases):
    h = fits.open(f'{F}/dl/{dd}/{star}_{b}_e3.fits')[1]; im = h.data.astype(float); w = WCS(h.header)
    ra0, de0, pmra, pmde = STARS[star]; dt = EP[b]-2017.5
    sx, sy = map(float, w.world_to_pixel_values(ra0 + pmra*dt/3.6e6/np.cos(np.radians(de0)), de0 + pmde*dt/3.6e6))
    ax_ = np.array([h.header['CRPIX1']-1, h.header['CRPIX2']-1]); gx, gy = np.array([sx, sy]) + R0*(ax_-[sx, sy])
    ix, iy = int(round(gx)), int(round(gy)); hw = 25; s = im[iy-hw:iy+hw+1, ix-hw:ix+hw+1]
    bg = np.median(s); sd = 1.4826*np.median(np.abs(s-bg))
    a.imshow(s, origin='lower', cmap='gray_r', vmin=bg-3*sd, vmax=bg+10*sd)
    a.plot(gx-ix+hw, gy-iy+hw, 'o', mfc='none', mec='r', ms=16)
    a.set_title(f'{star.capitalize()} {b}\npredicted at {np.hypot(gx-sx, gy-sy)*0.4:.1f}" from the star', fontsize=8.5); a.set_xticks([]); a.set_yticks([])
fig.suptitle('Red circle = 2.25 % of the way from the star (at the image date) to the camera reference point; stamps are 20" wide', fontsize=10)
plt.tight_layout(); plt.savefig(out, dpi=110)
