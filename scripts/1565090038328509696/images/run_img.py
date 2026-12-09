"""Measure one image: astrometric solution vs Gaia, halo models A/B, target fit, mirror apertures.
Returns dict (one row) plus the residual images for figures."""
import numpy as np
from scipy.ndimage import binary_dilation
import meas as M

def measure(img, wcs, mjd, sig0, satlevel=None, sat_grow=3, gmin=14, gmax=20.5, spikes_deg=(), extra_mask=None, det_rad_arcsec=1.5, alc_mask_arcsec=0.0):
    img = img.astype(float)
    mask = ~np.isfinite(img)
    if satlevel is not None: mask |= binary_dilation(img > 0.7 * satlevel, iterations=sat_grow)
    if extra_mask is not None: mask |= extra_mask
    sol = M.solve_frame(img, wcs, mjd, sig0, mask=mask, gmin=gmin, gmax=gmax, satlevel=satlevel)
    out = dict(mjd=mjd, year=M.mjd2yr(mjd))
    if not sol['ok']:
        out.update(status='no_astrometric_solution', n_ref=len(sol['refs'])); return out, None
    sc = M.pixscale(sol)
    out.update(n_ref=sol['n'], ref_rms_mas=sol['rms'] * 1000, pixscale=sc, fwhm_arcsec=2.355 * np.sqrt(sol['shape'][0] * sol['shape'][1]) * sc)
    # predicted positions
    tra, tde = M.propagate(M.TGT['ra'], M.TGT['dec'], M.TGT['pmra'], M.TGT['pmdec'], M.TGT['plx'], mjd)
    ara, ade = M.propagate(M.ALC['ra'], M.ALC['dec'], M.ALC['pmra'], M.ALC['pmdec'], M.ALC['plx'], mjd)
    txi, teta = M.tan_proj(tra, tde); axi, aeta = M.tan_proj(ara, ade)
    tx, ty = M.tan2pix(sol, txi, teta); cx, cy = M.tan2pix(sol, axi, aeta)
    out.update(pred_ra=tra, pred_dec=tde, alc_ra=ara, alc_dec=ade, tx_pred=tx, ty_pred=ty, cx=cx, cy=cy)
    ny, nx = img.shape
    if not (5 < tx < nx - 5 and 5 < ty < ny - 5):
        out.update(status='target_off_image'); return out, None
    if alc_mask_arcsec > 0:
        yy0, xx0 = np.mgrid[0:ny, 0:nx]; mask = mask | (np.hypot(xx0 - cx, yy0 - cy) * sc < alc_mask_arcsec)
    # saturation fraction near the target
    r3 = np.hypot(*np.mgrid[0:ny, 0:nx][::-1] - np.array([tx, ty])[:, None, None]) * sc < 3.0
    out['mask_frac_3as'] = float(mask[r3].mean())
    shape = sol['shape']
    others = []  # other Gaia stars near the target's annulus -> masked in wedge fit
    R = sol['refs']
    for _, s in R.iterrows(): others.append((s.x, s.y))
    resA = M.halo_rot180(img, cx, cy, mask=mask)
    resB, reg = M.halo_radial(img, cx, cy, tx, ty, sc, fwhm=2.355*np.sqrt(shape[0]*shape[1])*sc, mask=mask, other_srcs=others)
    # noise: robust scatter of residual in an annulus 4-8" around target excluding the target
    yy, xx = np.mgrid[0:ny, 0:nx]; rr = np.hypot(xx - tx, yy - ty) * sc
    res = {}
    for tag, rimg in (('A', resA), ('B', resB)):
        ann = (rr > 3 * out['fwhm_arcsec']) & (rr < 3 * out['fwhm_arcsec'] + 6) & np.isfinite(rimg) & ~mask
        noise = 1.4826 * np.median(np.abs(rimg[ann] - np.median(rimg[ann]))) if ann.sum() > 10 else np.nan
        rad = max(4, int(np.ceil(2.5 * np.sqrt(shape[0] * shape[1]))))
        ff = M.fit_star(rimg, tx, ty, None or np.sqrt(shape[0] * shape[1]), rad=rad, mask=mask, shape=shape, fix_pos=True, noise=noise)
        fr = M.fit_star(rimg, tx, ty, np.sqrt(shape[0] * shape[1]), rad=rad, mask=mask, shape=shape, fix_pos=False, noise=noise)
        # mirror apertures (forced) at Alcor radius
        mir = []
        for (mx, my) in M.mirror_pas(tx, ty, cx, cy, spikes_deg=spikes_deg):
            fm = M.fit_star(rimg, mx, my, np.sqrt(shape[0] * shape[1]), rad=rad, mask=mask, shape=shape, fix_pos=True, noise=noise)
            if fm is not None: mir.append(fm['flux'])
        mir = np.array(mir)
        msd = 1.4826 * np.median(np.abs(mir - np.median(mir))) if len(mir) >= 4 else np.nan
        d = dict(noise=noise, n_mirror=len(mir), mirror_med=np.median(mir) if len(mir) else np.nan, mirror_sd=msd)
        if ff is not None: d.update(fflux=ff['flux'], efflux=ff['eflux'])
        if fr is not None:
            xi, eta = M.pix2tan(sol, fr['x'], fr['y'])
            # astrometric error: centroid error in arcsec (+) ref-solution error
            exi = np.hypot(np.hypot(fr['ex'] * sc, fr['ey'] * sc) / np.sqrt(2), sol['rms'] / np.sqrt(max(sol['n'] - 3, 1)))
            d.update(x=fr['x'], y=fr['y'], flux=fr['flux'], eflux=fr['eflux'], xi=xi, eta=eta, epos=exi,
                     dxi_mas=(xi - txi) * 1000, deta_mas=(eta - teta) * 1000, chi2r=fr['chi2r'])
        res[tag] = d
        for k, v in d.items(): out[f'{tag}_{k}'] = v
    out['status'] = 'measured'
    return out, dict(img=img, resA=resA, resB=resB, mask=mask, sol=sol, tx=tx, ty=ty, cx=cx, cy=cy, sc=sc)

def calib_zp(refs, mags, emin=0.02):
    """refs: dataframe with flux (instr), mags: array aligned (nan if none). Returns zp, err, n (mag = zp - 2.5log10 flux)."""
    ok = np.isfinite(mags) & (refs.flux.values > 0)
    if ok.sum() < 3: return np.nan, np.nan, int(ok.sum())
    z = mags[ok] + 2.5 * np.log10(refs.flux.values[ok])
    for _ in range(3):
        med = np.median(z); s = 1.4826 * np.median(np.abs(z - med)); keep = np.abs(z - med) < max(3 * s, 0.05); z = z[keep]
    return float(np.median(z)), float(1.2533 * np.std(z) / np.sqrt(len(z))), int(len(z))
