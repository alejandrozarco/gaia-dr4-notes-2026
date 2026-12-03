import sys, glob, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from astropy.io import fits; from astropy.wcs import WCS; import warnings; warnings.filterwarnings('ignore')
F, out = sys.argv[1:3]
C = (201.30739, 54.98783); cd = np.cos(np.radians(C[1]))
objs = dict(k998=(149.594, 360.05, 60.3, -34.3), k947=(296.607, 258.865, 81.1, -63.6))
fig, ax = plt.subplots(2, 3, figsize=(8, 5.5))
for r, (n, (x, e, mx, my)) in enumerate(objs.items()):
    fs = sorted(glob.glob(f'{F}/dl/img_edge/{n}_*.fits'))
    for c, fn in enumerate(fs[:3]):
        b = fn.split('_')[-2]; yr = {'J': 2015.048, 'K': 2019.455, 'H': 2023.367}[b[0]]
        h = fits.open(fn)[1]; im = h.data.astype(float); w = WCS(h.header)
        xx, ee = x + mx*(yr-2019.455)/1000, e + my*(yr-2019.455)/1000
        px, py = map(float, w.world_to_pixel_values(C[0]+xx/3600/cd, C[1]+ee/3600))
        sx, sy = map(float, w.world_to_pixel_values(C[0]+x/3600/cd, C[1]+e/3600))
        bg = np.nanmedian(im); sd = 1.4826*np.nanmedian(np.abs(im-bg))
        ax[r, c].imshow(im, origin='lower', cmap='gray_r', vmin=bg-2*sd, vmax=bg+8*sd)
        ax[r, c].plot(px, py, 'o', mfc='none', mec='r', ms=14); ax[r, c].plot(sx, sy, '+c', ms=10)
        ax[r, c].set_xlim(px-20, px+20); ax[r, c].set_ylim(py-20, py+20); ax[r, c].set_title(f'{n} {b}', fontsize=8)
plt.tight_layout(); plt.savefig(out, dpi=100)
