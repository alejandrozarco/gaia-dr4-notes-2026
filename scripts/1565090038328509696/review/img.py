"""Inspect UHS J/H/K and Legacy z cutouts: spike/halo contamination at the target position.
Each aperture (r=1") has its own local sky (median of 3-6" annulus). Mirror apertures sit at the target's radius from Alcor
at other position angles (S spike = PA+180, E/W spikes = PA+-90, diagonals, and +-10 deg off the N spike).
Their residual flux measures what halo/spike structure leaves in a locally sky-subtracted 1" aperture at this radius."""
import numpy as np, warnings, csv
from astropy.io import fits
from astropy.wcs import WCS
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
warnings.simplefilter('ignore')
R = 'work/review'
I = R + '/dl/img/'
alc = (201.30739, 54.98783); tgt = (201.30792, 54.99695)
def offs(pa_deg, rho):
    pa = np.radians(pa_deg)
    return (alc[0] + rho*np.sin(pa)/3600/np.cos(np.radians(alc[1])), alc[1] + rho*np.cos(pa)/3600)
dx = (tgt[0]-alc[0])*np.cos(np.radians(alc[1]))*3600; dy = (tgt[1]-alc[1])*3600
rho = np.hypot(dx, dy); pa0 = np.degrees(np.arctan2(dx, dy))
print(f'target offset from Alcor: dE={dx:.2f}" dN={dy:.2f}" rho={rho:.2f}" PA={pa0:.1f} deg')

def load(fn):
    for e in fits.open(fn):
        if e.data is not None and e.data.ndim == 2:
            return e.data.astype(float), WCS(e.header)
fig, axs = plt.subplots(1, 4, figsize=(16, 4.4)); res = []
for ax, (fn, lab) in zip(axs, [('uhs_J.fits', 'UHS J 2015.05'), ('uhs_H.fits', 'UHS H 2023.37'), ('uhs_K.fits', 'UHS K 2019.45'), ('ls_dr10_z_alcor_150as.fits', 'LS DR10 z')]):
    d, w = load(I + fn)
    ps = float(np.abs(w.proj_plane_pixel_scales()[0].to_value('arcsec')))
    yy, xx = np.indices(d.shape)
    def phot(radec):
        x, y = w.world_to_pixel_values(radec[0], radec[1])
        rr = np.hypot(xx-x, yy-y)*ps
        ann = d[(rr > 3) & (rr < 6)]; sky = np.nanmedian(ann)
        mad = 1.4826*np.nanmedian(np.abs(ann - sky))
        n = np.sum(rr <= 1.0)
        return np.nansum(d[rr <= 1.0]) - sky*n, sky, mad, x, y, n
    ft, skyt, madt, xt, yt, n = phot(tgt)
    xa, ya = w.world_to_pixel_values(*alc)
    print(f'\n{lab}: pixscale {ps:.3f}"; target net {ft:.1f} (sky {skyt:.1f}, annulus MAD/pix {madt:.2f}, pure-noise sigma(ap)~{madt*np.sqrt(n):.1f})')
    mir = []
    for dpa in [180, 90, -90, 45, -45, 135, -135, 10, -10, 5, -5]:
        f, s, m, *_ = phot(offs(pa0+dpa, rho)); mir.append(f)
        print(f'   mirror PA {(pa0+dpa)%360:6.1f} (dPA {dpa:+4d}): net {f:10.1f}  ratio {f/ft:+.3f}  sky {s:.1f}')
        res.append([lab, (pa0+dpa) % 360, dpa, f, f/ft])
    mir = np.array(mir)
    print(f'   => rms of mirror residuals / target = {np.std(mir)/ft:.3f};  S-spike (dPA 180) / target = {mir[0]/ft:+.3f}')
    half = int(45/ps); cx, cy = int(round((xa+xt)/2)), int(round((ya+yt)/2))
    x0, y0 = max(cx-half, 0), max(cy-half, 0)
    sub = d[y0:cy+half, x0:cx+half]; v = sub - np.nanmedian(sub); s = np.nanstd(v[np.abs(v) < 5*np.nanstd(v)])
    ax.imshow(np.arcsinh(v/(3*s)), origin='lower', cmap='gray_r', vmin=-1, vmax=6)
    ax.plot(xt-x0, yt-y0, 'o', mfc='none', mec='r', ms=14); ax.plot(xa-x0, ya-y0, '+', color='b', ms=14)
    ax.set_title(lab + ' (red=target, blue=Alcor)', fontsize=9)
plt.tight_layout(); plt.savefig(R + '/cutouts_spike_check.png', dpi=110)
with open(R + '/spike_mirror_apertures.csv', 'w') as f:
    wr = csv.writer(f); wr.writerow(['image', 'pa_deg', 'dpa_from_target', 'net_flux_own_local_sky', 'ratio_to_target_net']); wr.writerows(res)
