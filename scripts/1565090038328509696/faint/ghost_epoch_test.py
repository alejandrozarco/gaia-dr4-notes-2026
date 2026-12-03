"""Per-epoch ghost test. For each UHS image: star position at the image epoch (Gaia DR4 proper motion applied), vector star->CRPIX (v),
centroid of the compact feature nearest the predicted ghost position, and its offset from the star (d). A ghost should have d parallel to v
with a constant |d|/|v| in every image and around both stars; a real companion keeps a fixed sky offset from its star instead.
Arg: faint/ folder. Prints a table."""
import sys, numpy as np, warnings
from astropy.io import fits; from astropy.wcs import WCS
warnings.filterwarnings('ignore')
F = sys.argv[1]
STARS = dict(alcor=(201.30738749, 54.98783223, 120.21, -16.04), mizar=(200.98246193, 54.92524938, 119.01, -25.97))  # ra, dec (2017.5), pm
EP = dict(J15=2015.05, J17=2017.47, K19=2019.45, H23=2023.37)
R0 = 0.0228
def cen(im, x, y, hw=3):
    ix, iy = int(round(x)), int(round(y)); s = im[iy-hw:iy+hw+1, ix-hw:ix+hw+1].astype(float)
    s = s - np.median(im[iy-12:iy+13, ix-12:ix+13]); s[s < 0] = 0
    yy, xx = np.mgrid[-hw:hw+1, -hw:hw+1]; f = s.sum()
    return ix + (s*xx).sum()/f, iy + (s*yy).sum()/f, f
print("star,band,epoch,v_len_arcsec,v_pa_deg,pred_dx_px,pred_dy_px,found_minus_pred_px_x,found_minus_pred_px_y,miss_arcsec,ratio_found,angle_d_minus_v_deg,sky_dE_arcsec,sky_dN_arcsec,peak_flux")
for star, dd, bands in (("alcor", "img", ["J15", "J17", "K19", "H23"]), ("mizar", "img_mizar", ["J15", "K19", "H23"])):
    ra0, de0, pmra, pmde = STARS[star]
    for b in bands:
        h = fits.open(f"{F}/dl/{dd}/{star}_{b}_e3.fits")[1]; im = h.data.astype(float); w = WCS(h.header)
        dt = EP[b] - 2017.5
        ra = ra0 + pmra*dt/3.6e6/np.cos(np.radians(de0)); de = de0 + pmde*dt/3.6e6
        sx, sy = map(float, w.world_to_pixel_values(ra, de)); ax = np.array([h.header['CRPIX1']-1, h.header['CRPIX2']-1])
        v = ax - [sx, sy]; g = np.array([sx, sy]) + R0*v
        # brightest pixel within 8 px of the prediction, then centroid
        ix, iy = int(round(g[0])), int(round(g[1])); sub = im[iy-8:iy+9, ix-8:ix+9]
        j, i = np.unravel_index(np.argmax(sub), sub.shape); px, py, fl = cen(im, ix-8+i, iy-8+j)
        d = np.array([px, py]) - [sx, sy]
        ratio = (d@v)/(v@v); ang = np.degrees(np.arctan2(d[0]*v[1]-d[1]*v[0], d@v))
        r1, d1 = map(float, w.pixel_to_world_values(px, py))
        dE = (r1-ra)*np.cos(np.radians(de))*3600; dN = (d1-de)*3600
        r2, d2 = map(float, w.pixel_to_world_values(*ax)); vE = (r2-ra)*np.cos(np.radians(de))*3600; vN = (d2-de)*3600
        print(f"{star},{b},{EP[b]},{np.hypot(vE,vN):.1f},{np.degrees(np.arctan2(vE,vN))%360:.2f},{R0*v[0]:.2f},{R0*v[1]:.2f},{px-g[0]:.2f},{py-g[1]:.2f},{np.hypot(px-g[0],py-g[1])*0.4:.2f},{ratio:.5f},{ang:.2f},{dE:.3f},{dN:.3f},{fl:.0f}")
