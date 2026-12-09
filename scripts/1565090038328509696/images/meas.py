"""Shared measurement code for the image update of note 1, 2026-12-08 (numpy/scipy/astropy only).
Gaia propagation with parallax, Gaussian PSF fits, affine astrometric solution against Gaia,
two Alcor-halo models (A: 180-deg point reflection about Alcor, B: polar wedge polynomial), forced/free target fits,
mirror apertures at Alcor's radius."""
import os, numpy as np, pandas as pd
from scipy.optimize import least_squares
from scipy.ndimage import map_coordinates
from astropy.io import fits
from astropy.wcs import WCS
from astropy.time import Time
from astropy.coordinates import get_body_barycentric
import warnings; warnings.filterwarnings('ignore')

W = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TGT = dict(source_id='1565090038328509696', ra=201.30792448723017, dec=54.99694721950663, plx=40.66439110609879,
           pmra=114.55365722502692, pmdec=-11.605950531316044)
ALC = dict(source_id='1565090003967879424', ra=201.30738749169203, dec=54.98783223251232, plx=40.5871724885228,
           pmra=112.6135502250644, pmdec=-31.19025847211528)
EXCL_IDS = {'1565090038328509696', '1565090003967879424'}
RA0, DEC0 = TGT['ra'], TGT['dec']   # tangent point

def mjd2yr(mjd): return 2000.0 + (mjd - 51544.5) / 365.25

def earth_xyz(mjd):
    p = get_body_barycentric('earth', Time(mjd, format='mjd', scale='tdb'))
    return p.x.to('au').value, p.y.to('au').value, p.z.to('au').value

def plx_factors(ra, dec, mjd):
    X, Y, Z = earth_xyz(mjd); a, d = np.radians(ra), np.radians(dec)
    return X * np.sin(a) - Y * np.cos(a), X * np.cos(a) * np.sin(d) + Y * np.sin(a) * np.sin(d) - Z * np.cos(d)

def propagate(ra, dec, pmra, pmdec, plx, mjd, ep=2017.5):
    """ra,dec (deg) at ep -> apparent (geocentric-parallax) position at mjd. pm mas/yr, plx mas."""
    dt = mjd2yr(mjd) - ep
    fa, fd = plx_factors(ra, dec, mjd)
    dxi = pmra * dt + plx * fa; deta = pmdec * dt + plx * fd   # mas
    return ra + dxi / 3.6e6 / np.cos(np.radians(dec)), dec + deta / 3.6e6

def tan_proj(ra, dec, ra0=RA0, dec0=DEC0):
    a, d, a0, d0 = map(np.radians, (ra, dec, ra0, dec0))
    c = np.sin(d) * np.sin(d0) + np.cos(d) * np.cos(d0) * np.cos(a - a0)
    xi = np.cos(d) * np.sin(a - a0) / c; eta = (np.sin(d) * np.cos(d0) - np.cos(d) * np.sin(d0) * np.cos(a - a0)) / c
    return np.degrees(xi) * 3600, np.degrees(eta) * 3600   # arcsec

def tan_deproj(xi, eta, ra0=RA0, dec0=DEC0):
    xi, eta = np.radians(np.asarray(xi) / 3600), np.radians(np.asarray(eta) / 3600); a0, d0 = np.radians(ra0), np.radians(dec0)
    den = np.cos(d0) - eta * np.sin(d0)
    a = a0 + np.arctan2(xi, den); d = np.arctan2(np.sin(d0) + eta * np.cos(d0), np.sqrt(xi ** 2 + den ** 2))
    return np.degrees(a) % 360, np.degrees(d)

def gaia_refs():
    g = pd.read_csv(os.path.join(W, 'data/gaia_dr4_9arcmin_copy.csv'), dtype={'source_id': str})
    g = g[~g.source_id.isin(EXCL_IDS)]
    # exclude obvious bright stars (Mizar etc.) and anything within 15" of Alcor
    sep = np.hypot((g.ra - ALC['ra']) * np.cos(np.radians(ALC['dec'])), g.dec - ALC['dec']) * 3600
    g = g[(sep > 15) & (g.phot_g_mean_mag > 12)].copy()
    g['five'] = g.parallax.notna() & g.pmra.notna()
    return g

# ---------------- PSF fitting ----------------
def gauss2d(p, x, y):
    amp, x0, y0, sx, sy, th, b0, bx, by = p
    ct, st = np.cos(th), np.sin(th)
    u = (x - x0) * ct + (y - y0) * st; v = -(x - x0) * st + (y - y0) * ct
    return amp * np.exp(-0.5 * (u ** 2 / sx ** 2 + v ** 2 / sy ** 2)) + b0 + bx * (x - x0) + by * (y - y0)

def fit_star(img, x0, y0, sig0, rad=None, mask=None, shape=None, fix_pos=False, noise=None):
    """Fit Gaussian + plane in a stamp. shape=(sx,sy,th) fixes the shape. Returns dict or None.
    x0,y0 are 0-based pixel coords."""
    rad = rad or max(4, int(np.ceil(3 * sig0)))
    xi, yi = int(round(x0)), int(round(y0))
    ny, nx = img.shape
    if xi - rad < 0 or yi - rad < 0 or xi + rad + 1 > nx or yi + rad + 1 > ny: return None
    st = img[yi - rad:yi + rad + 1, xi - rad:xi + rad + 1].astype(float)
    yy, xx = np.mgrid[yi - rad:yi + rad + 1, xi - rad:xi + rad + 1]
    good = np.isfinite(st)
    if mask is not None: good &= ~mask[yi - rad:yi + rad + 1, xi - rad:xi + rad + 1]
    if good.sum() < 0.6 * good.size: return None
    x, y, z = xx[good].astype(float), yy[good].astype(float), st[good]
    bg = np.median(z); amp0 = max(z.max() - bg, 1e-6)
    if noise is None:
        edge = np.r_[st[0], st[-1], st[:, 0], st[:, -1]]; edge = edge[np.isfinite(edge)]
        noise = 1.4826 * np.median(np.abs(edge - np.median(edge))) if edge.size > 5 else np.std(z)
        noise = max(noise, 1e-9)
    if shape is None:
        p0 = [amp0, x0, y0, sig0, sig0, 0.0, bg, 0, 0]
        lo = [-np.inf, x0 - rad / 2, y0 - rad / 2, 0.3, 0.3, -np.pi, -np.inf, -np.inf, -np.inf]
        hi = [np.inf, x0 + rad / 2, y0 + rad / 2, 3 * sig0 + 3, 3 * sig0 + 3, np.pi, np.inf, np.inf, np.inf]
        f = lambda p: (gauss2d(p, x, y) - z) / noise
        try: r = least_squares(f, p0, bounds=(lo, hi))
        except Exception: return None
        p = r.x; J = r.jac
    else:
        sx, sy, th = shape
        if fix_pos:
            f = lambda q: (gauss2d([q[0], x0, y0, sx, sy, th, q[1], q[2], q[3]], x, y) - z) / noise
            r = least_squares(f, [amp0, bg, 0, 0]); q = r.x
            p = np.array([q[0], x0, y0, sx, sy, th, q[1], q[2], q[3]]); J = r.jac
        else:
            f = lambda q: (gauss2d([q[0], q[1], q[2], sx, sy, th, q[3], q[4], q[5]], x, y) - z) / noise
            lo = [-np.inf, x0 - 4, y0 - 4, -np.inf, -np.inf, -np.inf]; hi = [np.inf, x0 + 4, y0 + 4, np.inf, np.inf, np.inf]
            try: r = least_squares(f, [amp0, x0, y0, bg, 0, 0], bounds=(lo, hi))
            except Exception: return None
            q = r.x; p = np.array([q[0], q[1], q[2], sx, sy, th, q[3], q[4], q[5]]); J = r.jac
    chi2 = np.sum(r.fun ** 2); dof = max(len(z) - J.shape[1], 1)
    try: cov = np.linalg.inv(J.T @ J) * max(chi2 / dof, 1.0)
    except Exception: return None
    e = np.sqrt(np.clip(np.diag(cov), 0, None))
    sx, sy = p[3], p[4]
    flux = 2 * np.pi * p[0] * sx * sy
    if shape is None: ef = flux * np.hypot(e[0] / abs(p[0]) if p[0] else np.inf, 0)
    else: ef = 2 * np.pi * e[0] * sx * sy
    out = dict(x=p[1], y=p[2], amp=p[0], sx=sx, sy=sy, th=p[5], flux=flux, eflux=ef, chi2r=chi2 / dof, noise=noise, bg=p[6])
    if fix_pos: out.update(ex=np.nan, ey=np.nan)
    elif shape is None: out.update(ex=e[1], ey=e[2])
    else: out.update(ex=e[1], ey=e[2])
    return out

# ---------------- astrometric solution ----------------
def affine_fit(px, py, xi, eta, w=None, clip=3.0, it=8):
    """Weighted affine: xi = a0 + a1 px + a2 py ; eta = b0 + b1 px + b2 py. MAD clipping.
    Returns coeffs, residual rms (arcsec, per axis, unweighted over used), used mask."""
    w = np.ones(len(px)) if w is None else np.asarray(w, float)
    use = np.ones(len(px), bool)
    Af = np.c_[np.ones(len(px)), px, py]
    for _ in range(it):
        sw = np.sqrt(w[use])
        ca, *_ = np.linalg.lstsq(Af[use] * sw[:, None], xi[use] * sw, rcond=None)
        cb, *_ = np.linalg.lstsq(Af[use] * sw[:, None], eta[use] * sw, rcond=None)
        r = np.hypot(Af @ ca - xi, Af @ cb - eta)
        s = 1.4826 * np.median(r[use]) / 1.1774 * 1.0   # Rayleigh median -> per-axis sigma
        new = r < max(clip * s, 0.015)
        if new.sum() < 5 or (new == use).all(): break
        use = new
    rms = np.sqrt(np.mean(r[use] ** 2) / 2)
    return ca, cb, rms, use

def solve_frame(img, wcs, mjd, sig0, mask=None, gmin=14, gmax=20.5, maxsep_arcsec=None, mincount=None, satlevel=None):
    """Measure Gaia reference stars in the frame; return dict with affine solution."""
    g = gaia_refs(); g = g[(g.phot_g_mean_mag > gmin) & (g.phot_g_mean_mag < gmax)]
    pm_ok = g.pmra.notna()
    ra_e, de_e = propagate(g.ra.values, g.dec.values, np.where(pm_ok, g.pmra, 0), np.where(pm_ok, g.pmdec, 0),
                           np.where(g.parallax.notna(), g.parallax, 0), mjd)
    px, py = wcs.all_world2pix(ra_e, de_e, 0)
    ny, nx = img.shape
    rows = []
    for k in range(len(g)):
        if not (10 < px[k] < nx - 10 and 10 < py[k] < ny - 10): continue
        f = fit_star(img, px[k], py[k], sig0, mask=mask)
        if f is None or not np.isfinite(f['ex']) or f['flux'] <= 0: continue
        if satlevel is not None and f['amp'] + f['bg'] > 0.8 * satlevel: continue
        if np.hypot(f['x'] - px[k], f['y'] - py[k]) > 3 * sig0 + 2: continue
        if f['ex'] > 0.5 or f['ey'] > 0.5: continue
        xi, eta = tan_proj(ra_e[k], de_e[k])
        rows.append(dict(source_id=g.source_id.values[k], G=g.phot_g_mean_mag.values[k], five=bool(pm_ok.values[k]), x=f['x'], y=f['y'],
                         ex=f['ex'], ey=f['ey'], xi=xi, eta=eta, flux=f['flux'], eflux=f['eflux'], sx=f['sx'], sy=f['sy'], th=f['th'],
                         ra_ep=ra_e[k], dec_ep=de_e[k]))
    R = pd.DataFrame(rows)
    if len(R) < 5: return dict(ok=False, refs=R)
    ms = np.median(np.sqrt(R.sx * R.sy)); rs = np.sqrt(R.sx * R.sy) / ms
    R = R[(rs > 0.7) & (rs < 1.35) & (np.maximum(R.sx, R.sy) / np.minimum(R.sx, R.sy) < 1.6)].reset_index(drop=True)
    if len(R) < 5: return dict(ok=False, refs=R)
    # 2-param Gaia stars: inflate (not used in fit if enough 5p stars)
    use5 = R.five.values
    sel = use5 if use5.sum() >= 6 else np.ones(len(R), bool)
    psc = np.sqrt(abs(np.linalg.det(wcs.pixel_scale_matrix))) * 3600
    ecen = np.hypot(R.ex.values, R.ey.values) / np.sqrt(2) * psc
    wts = 1.0 / (ecen ** 2 + (0.02) ** 2)
    hra, hde = wcs.all_pix2world(R.x.values, R.y.values, 0); R['hxi'], R['heta'] = tan_proj(hra, hde)
    ca, cb, rms, used = affine_fit(R.hxi.values[sel], R.heta.values[sel], R.xi.values[sel], R.eta.values[sel], w=wts[sel])
    R['used'] = False; R.loc[np.where(sel)[0][used], 'used'] = True
    Af = np.c_[np.ones(len(R)), R.hxi, R.heta]
    R['dxi'] = (Af @ ca - R.xi) * 1000; R['deta'] = (Af @ cb - R.eta) * 1000
    # PSF shape from used refs (median)
    shp = (np.median(R.sx[R.used]), np.median(R.sy[R.used]), np.median(R.th[R.used]))
    return dict(ok=True, ca=ca, cb=cb, rms=rms, n=int(R.used.sum()), refs=R, shape=shp, wcs=wcs)

def pix2tan(sol, x, y):
    hra, hde = sol['wcs'].all_pix2world(np.atleast_1d(x), np.atleast_1d(y), 0); hx, he = tan_proj(hra, hde)
    a = sol['ca'][0] + sol['ca'][1] * hx + sol['ca'][2] * he; b = sol['cb'][0] + sol['cb'][1] * hx + sol['cb'][2] * he
    return (a[0], b[0]) if np.ndim(x) == 0 else (a, b)

def tan2pix(sol, xi, eta):
    M_ = np.array([[sol['ca'][1], sol['ca'][2]], [sol['cb'][1], sol['cb'][2]]])
    v = np.linalg.solve(M_, np.array([xi - sol['ca'][0], eta - sol['cb'][0]]))
    ra, de = tan_deproj(v[0], v[1]); px, py = sol['wcs'].all_world2pix(np.atleast_1d(ra), np.atleast_1d(de), 0)
    return float(px[0]), float(py[0])

def pixscale(sol):
    return np.sqrt(abs(np.linalg.det(sol['wcs'].pixel_scale_matrix))) * 3600

# ---------------- halo models ----------------
def halo_rot180(img, cx, cy, mask=None):
    ny, nx = img.shape; yy, xx = np.mgrid[0:ny, 0:nx]
    im = img.astype(float).copy()
    if mask is not None: im[mask] = np.nan
    rot = map_coordinates(np.nan_to_num(im, nan=np.nan), [2 * cy - yy, 2 * cx - xx], order=1, cval=np.nan)
    return img - rot

def halo_wedge(img, cx, cy, tx, ty, scale, mask=None, dr=14.0, dth_deg=20.0, excl=4.0, other_srcs=()):
    """Polar polynomial (cubic r, quadratic theta) fitted in a wedge around the target's PA, target masked."""
    ny, nx = img.shape; yy, xx = np.mgrid[0:ny, 0:nx]
    r = np.hypot(xx - cx, yy - cy) * scale; th = np.arctan2(yy - cy, xx - cx)
    rt = np.hypot(tx - cx, ty - cy) * scale; tht = np.arctan2(ty - cy, tx - cx)
    dth = np.angle(np.exp(1j * (th - tht)))
    reg = (np.abs(r - rt) < dr) & (np.abs(dth) < np.radians(dth_deg))
    fitm = reg & (np.hypot(xx - tx, yy - ty) * scale > excl) & np.isfinite(img)
    if mask is not None: fitm &= ~mask
    for (sx, sy) in other_srcs: fitm &= np.hypot(xx - sx, yy - sy) * scale > 3.0
    u = (r - rt) / dr; v = dth / np.radians(dth_deg)
    def design(u, v): return np.c_[np.ones_like(u), u, u ** 2, u ** 3, v, v ** 2, u * v, u ** 2 * v, u * v ** 2, v ** 3, v ** 4]
    z = img[fitm].astype(float)
    A = design(u[fitm], v[fitm])
    use = np.ones(len(z), bool)
    for _ in range(4):
        c, *_ = np.linalg.lstsq(A[use], z[use], rcond=None); res = z - A @ c
        s = 1.4826 * np.median(np.abs(res[use])); use = np.abs(res) < 3 * s
    model = np.full(img.shape, np.nan); model[reg] = design(u[reg], v[reg]) @ c
    return img - model, reg

def mirror_pas(tx, ty, cx, cy, nang=16, avoid_deg=12.0, spikes_deg=()):
    """Positions at the target's radius from Alcor at other PAs, avoiding the target and listed spike angles (image angles)."""
    r = np.hypot(tx - cx, ty - cy); th0 = np.arctan2(ty - cy, tx - cx); out = []
    for k in range(1, nang):
        th = th0 + 2 * np.pi * k / nang
        bad = abs(np.degrees(np.angle(np.exp(1j * (th - th0))))) < avoid_deg
        for s in spikes_deg:
            for kk in range(4):
                if abs(np.degrees(np.angle(np.exp(1j * (th - np.radians(s + 90 * kk)))))) < 6: bad = True
        if not bad: out.append((cx + r * np.cos(th), cy + r * np.sin(th)))
    return out

def halo_radial(img, cx, cy, tx, ty, scale, fwhm, mask=None, other_srcs=(), dth_deg=12.0, rin_f=2.0, rout=10.0):
    """Per-azimuth radial interpolation (follows radial spikes): for each 1-pixel-wide azimuth bin around the target PA,
    fit a quadratic in r to pixels at rin..rout arcsec on both sides of the target radius (target +-rin masked)."""
    ny, nx = img.shape; yy, xx = np.mgrid[0:ny, 0:nx]
    r = np.hypot(xx - cx, yy - cy) * scale; th = np.arctan2(yy - cy, xx - cx)
    rt = np.hypot(tx - cx, ty - cy) * scale; tht = np.arctan2(ty - cy, tx - cx)
    dth = np.angle(np.exp(1j * (th - tht)))
    rin = max(rin_f * fwhm, 2.5 * scale)
    if rin > 0.8 * rout: rout = rin + 10.0   # only for very broad PSFs (WISE)
    if fwhm > 4.0: dth_deg = max(dth_deg, np.degrees(4.5 * fwhm / rt))   # WISE: wedge wider than the fit stamp
    reg = (np.abs(r - rt) < rout) & (np.abs(dth) < np.radians(dth_deg))
    good = np.isfinite(img)
    if mask is not None: good &= ~mask
    for (sx, sy) in other_srcs:
        if np.hypot(sx - tx, sy - ty) * scale > 1.0: good &= np.hypot(xx - sx, yy - sy) * scale > 2.0 * fwhm
    binw = scale / rt * 1.2   # radians, ~1.2 px at target radius
    model = np.full(img.shape, np.nan)
    b = np.round(dth / binw).astype(int)
    for k in np.unique(b[reg]):
        inb = reg & (b == k)
        fm = inb & good & (np.abs(r - rt) > rin)
        if fm.sum() < 5: continue
        u = r[fm] - rt; z = img[fm]
        A = np.c_[np.ones_like(u), u, u ** 2]
        use = np.ones(len(z), bool)
        for _ in range(3):
            c, *_ = np.linalg.lstsq(A[use], z[use], rcond=None); res = z - A @ c
            s = 1.4826 * np.median(np.abs(res[use])) + 1e-12; use = np.abs(res) < 3 * s
        uu = r[inb] - rt
        model[inb] = c[0] + c[1] * uu + c[2] * uu ** 2
    return img - model, reg
