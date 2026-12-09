"""Sequence figure + blink GIF: re-measure a chosen set of images, resample the Alcor-subtracted (rot180) image onto a common
north-up tangent-plane grid around the source's 2017.5 position (Gaia-reference-star solution), mark predictions."""
import sys, os, glob, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.ndimage import map_coordinates
from astropy.io import fits; from astropy.wcs import WCS; from astropy.time import Time
from PIL import Image
import meas as M, run_img as RI
W = M.W
HALF, STEP = 9.0, 0.2   # arcsec
g = np.arange(-HALF, HALF + 1e-9, STEP); XI, ETA = np.meshgrid(-g, g)   # east to the left

def resample(ctx, im):
    sol = ctx['sol']; ca, cb = sol['ca'], sol['cb']
    Mx = np.array([[ca[1], ca[2]], [cb[1], cb[2]]]); Mi = np.linalg.inv(Mx)
    v = Mi @ np.vstack([XI.ravel() - ca[0], ETA.ravel() - cb[0]])
    ra, de = M.tan_deproj(v[0], v[1]); px, py = sol['wcs'].all_world2pix(ra, de, 0)
    return map_coordinates(np.nan_to_num(im, nan=0.0), [py, px], order=1, cval=np.nan).reshape(XI.shape)

sel = []
for f in sorted(glob.glob(os.path.join(W, 'raw/2mass/ki0*_cut15.fits'))): sel.append(('2MASS', 'Ks', f))
for f in sorted(glob.glob(os.path.join(W, 'raw/2mass/hi0410220_cut15.fits'))): sel.append(('2MASS', 'H', f))
for f in sorted(glob.glob(os.path.join(W, 'raw/sdss/frame-z-*.fits.bz2'))):
    if '0013' not in f: sel.append(('SDSS', 'z', f))
ps = pd.read_csv(os.path.join(W, 'out/meas_ps1.csv'))
ps = ps[(ps.status == 'measured') & (ps.type == 'warp') & ps.band.isin(['i', 'y', 'z'])].copy()
ps['sn'] = ps.A_flux / np.hypot(ps.A_eflux, ps.A_mirror_sd); ps['yr'] = np.floor(ps.year)
ps = ps[ps.sn >= 5]
for _, r in ps.sort_values('sn', ascending=False).groupby('yr').head(1).sort_values('mjd').iterrows():
    sel.append(('PS1', r.band, os.path.join(W, 'raw/ps1_1600', r.file)))
for f in sorted(glob.glob(os.path.join(W, 'raw/uhs_local/*.fits'))): sel.append(('UHS', '', f))
for f in ['allwise_2017p545_w1_img_m.fits', 'neo11_2017p545_w1_img_m.fits']: sel.append(('unWISE', 'W1', os.path.join(W, 'raw/unwise', f)))
sel.append(('DSS', 'POSS-II IR', os.path.join(W, 'raw/dss/poss2ukstu_ir.fits')))

panels = []
for sv, band, f in sel:
    fn = os.path.basename(f)
    if sv == '2MASS':
        h = fits.open(f)[0]; img = h.data.astype(float); wcs = WCS(h.header)
        tb = [l.split() for l in open(os.path.join(W, 'raw/q/2mass_ibe_full.tbl')).read().splitlines() if not l[:1] in '\\|']
        ut = {r[3].split('.')[0]: (r[8], r[9]) for r in tb}[fn.replace('_cut15.fits', '')]
        mjd = Time(('20' if ut[0][0] == '0' else '19') + ut[0][:2] + '-' + ut[0][2:4] + '-' + ut[0][4:6] + 'T' + ut[1]).mjd
        kw = dict(sig0=1.2, gmin=12.5, gmax=19.5)
    elif sv == 'SDSS':
        h = fits.open(f)[0]; img = h.data.astype(float); wcs = WCS(h.header); mjd = h.header['TAI'] / 86400
        kw = dict(sig0=1.5, satlevel=0.5 * np.nanmax(img), sat_grow=4, gmin=14, gmax=21, alc_mask_arcsec=10.0)
    elif sv == 'PS1':
        h = fits.open(f)[0]; img = h.data.astype(float); wcs = WCS(h.header); mjd = h.header['MJD-OBS']
        kw = dict(sig0=1.9, satlevel=h.header.get('CELL.SATURATION'), sat_grow=4, gmin=14.5, gmax=21, alc_mask_arcsec=8.0)
    elif sv == 'UHS':
        hh = fits.open(f); band = hh[0].header['FILTER'].strip(); mjd = hh[0].header['MJD-OBS']; img = hh[1].data.astype(float); wcs = WCS(hh[1].header)
        kw = dict(sig0=hh[1].header.get('SEEING', 2.5) / 2.355, gmin=14, gmax=20.5, alc_mask_arcsec=8.0)
    elif sv == 'unWISE':
        h = fits.open(f)[0]; w0 = WCS(h.header); x0, y0 = w0.all_world2pix(201.3077, 54.9924, 0); x0, y0 = int(x0), int(y0)
        img = h.data[y0 - 130:y0 + 130, x0 - 130:x0 + 130].astype(float); wcs = w0[y0 - 130:y0 + 130, x0 - 130:x0 + 130]
        mjd = pd.read_csv(os.path.join(W, 'out/meas_wise.csv')).set_index('file').loc[fn, 'mjd']
        kw = dict(sig0=0.95, gmin=13, gmax=18.5, alc_mask_arcsec=12.0)
    else:
        h = fits.open(f)[0]; img = h.data.astype(float); wcs = WCS(h.header); d = h.header['DATE-OBS']
        mjd = Time(d[:10]).mjd + (int(d[11:13]) + int(d[14:16]) / 60) / 24; kw = dict(sig0=1.3, gmin=12.5, gmax=20.0, alc_mask_arcsec=10.0)
    out, ctx = RI.measure(img, wcs, mjd, **kw)
    if ctx is None: print('skip', fn, out.get('status')); continue
    st = resample(ctx, ctx['resA'])
    # predicted positions relative to the 2017.5 Gaia position (arcsec): Gaia track, Alcor motion, stationary
    tra, tde = M.propagate(M.TGT['ra'], M.TGT['dec'], M.TGT['pmra'], M.TGT['pmdec'], M.TGT['plx'], mjd); gx, gy = M.tan_proj(tra, tde)
    ara, ade = M.propagate(M.TGT['ra'], M.TGT['dec'], M.ALC['pmra'], M.ALC['pmdec'], M.TGT['plx'], mjd); ax_, ay_ = M.tan_proj(ara, ade)
    meas = (out.get('A_xi', np.nan), out.get('A_eta', np.nan))
    panels.append(dict(label=f"{sv} {band}\n{M.mjd2yr(mjd):.2f}", year=M.mjd2yr(mjd), st=st, g=(gx, gy), a=(ax_, ay_), m=meas))
    print(sv, band, fn[:40], round(M.mjd2yr(mjd), 2), flush=True)

panels.sort(key=lambda p: p['year'])
def show(ax, p):
    st = p['st']; v = st[np.isfinite(st)]
    c = st[(np.abs(XI) < 3) & (np.abs(ETA) < 3)]; c = c[np.isfinite(c)]
    lo = np.percentile(v, 5); hi = max(np.percentile(c, 99.5) if c.size else np.percentile(v, 99.5), lo + 1e-9)
    ax.imshow(st, origin='lower', cmap='gray_r', vmin=lo, vmax=hi, extent=[HALF + STEP / 2, -HALF - STEP / 2, -HALF - STEP / 2, HALF + STEP / 2])
    ax.plot(*p['g'], marker='+', color='tab:red', ms=16, mew=1.0, ls='none')
    ax.plot(0, 0, marker='o', mfc='none', color='tab:blue', ms=11, mew=0.9, ls='none')
    ax.plot(*p['a'], marker='x', color='tab:orange', ms=8, mew=0.9, ls='none')
    ax.set_xlim(HALF, -HALF); ax.set_ylim(-HALF, HALF); ax.set_xticks([]); ax.set_yticks([])
    ax.set_title(p['label'], fontsize=8)
n = len(panels); nc = 6; nr = int(np.ceil(n / nc))
fig, axs = plt.subplots(nr, nc, figsize=(2.3 * nc, 2.55 * nr + 0.6))
for ax in axs.ravel(): ax.axis('off')
for ax, p in zip(axs.ravel(), panels): ax.axis('on'); show(ax, p)
fig.suptitle('Gaia DR4 1565090038328509696: Alcor-subtracted (180-deg rotation) images, 18" x 18", N up E left, aligned on Gaia DR4 reference stars\n'
             'red +: Gaia DR4 track (pm + parallax) at that epoch;  blue o: Gaia 2017.5 position (a source fixed on the sky);  orange x: 2017.5 position moved with Alcor\'s DR4 motion', fontsize=8.5)
fig.tight_layout(rect=[0, 0, 1, 0.93]); fig.savefig(os.path.join(W, 'figs/sequence_grid.png'), dpi=110); plt.close(fig)
frames = []
for p in panels:
    fg, ax = plt.subplots(figsize=(4, 4.3)); show(ax, p); ax.set_title(p['label'].replace('\n', '  '), fontsize=10); fg.tight_layout()
    fg.canvas.draw(); im = np.asarray(fg.canvas.buffer_rgba())[..., :3]; frames.append(Image.fromarray(im)); plt.close(fg)
frames[0].save(os.path.join(W, 'figs/sequence_blink.gif'), save_all=True, append_images=frames[1:], duration=700, loop=0)
print('panels', n)
