"""Stamps at predicted per-epoch positions. usage: stamps.py F tag out.png  name:xi:eta:yr0:mux:muy ..."""
import sys, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from astropy.io import fits; from astropy.wcs import WCS; import warnings; warnings.filterwarnings('ignore')
F, tag, out = sys.argv[1:4]; objs = [a.split(':') for a in sys.argv[4:]]
C = dict(alcor=(201.30739, 54.98783), mizar=(200.98246, 54.92525), mizarE=(200.98246, 54.92525))[tag]
idir = dict(alcor='img', mizar='img_mizar', mizarE='img_mizarE')[tag]
ims = [('J15', 2015.048), ('J17', 2017.47), ('K19', 2019.455), ('H23', 2023.367)] if tag != 'mizar' else [('J15', 2015.048), ('K19', 2019.455), ('H23', 2023.367)]
H = {}
for b, yr in ims:
    h = fits.open(f'{F}/dl/{idir}/{tag}_{b}_e3.fits'); H[b] = (h[1].data.astype(float), WCS(h[1].header), yr)
half = 20  # px -> 8"
fig, ax = plt.subplots(len(objs), len(ims), figsize=(10, 2.6*len(objs)), squeeze=False)
for k, (name, xi, eta, yr0, mux, muy) in enumerate(objs):
    xi, eta, yr0, mux, muy = map(float, (xi, eta, yr0, mux, muy))
    for c, (b, (im, w, yr)) in enumerate(H.items()):
        dt = yr - yr0
        x1, e1 = xi + mux*dt/1000, eta + muy*dt/1000
        ra = C[0] + x1/3600/np.cos(np.radians(C[1])); de = C[1] + e1/3600
        px, py = w.world_to_pixel_values(ra, de); ix, iy = int(round(float(px))), int(round(float(py)))
        ra0 = C[0] + xi/3600/np.cos(np.radians(C[1])); de0 = C[1] + eta/3600
        qx, qy = w.world_to_pixel_values(ra0, de0)
        s = im[max(iy-half, 0):iy+half+1, max(ix-half, 0):ix+half+1]
        if s.size == 0 or ix-half < 0 or iy-half < 0 or ix+half >= im.shape[1] or iy+half >= im.shape[0]: ax[k, c].set_title(f'{name} {b} off-image', fontsize=8); ax[k, c].axis('off'); continue
        bg = np.median(s); sd = 1.4826*np.median(np.abs(s-bg))
        ax[k, c].imshow(s, origin='lower', cmap='gray_r', vmin=bg-2*sd, vmax=bg+8*sd, extent=(-half-.5, half+.5, -half-.5, half+.5))
        ax[k, c].plot(px-ix, py-iy, 'o', mfc='none', mec='r', ms=14)
        ax[k, c].plot(float(qx)-ix, float(qy)-iy, '+', color='c', ms=10)
        ax[k, c].set_title(f'{name} {b}', fontsize=8); ax[k, c].set_xticks([]); ax[k, c].set_yticks([])
fig.suptitle('red circle: position moved with fitted motion; cyan +: position at first epoch (16" stamps, pixel axes)', fontsize=8)
plt.tight_layout(); plt.savefig(out, dpi=110)
