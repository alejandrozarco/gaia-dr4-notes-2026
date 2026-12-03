"""Own centroids on the UHS stacks, tied to Gaia DR4 background stars per image; linear motion fit for chosen targets.
usage: imastrom.py F tag name:xi:eta[:mux:muy] ...  (xi,eta at 2015.05 in arcsec from host 2017.5 pos)"""
import sys, numpy as np, pandas as pd
from astropy.io import fits; from astropy.wcs import WCS; import warnings; warnings.filterwarnings('ignore')
from scipy.optimize import least_squares
F, tag = sys.argv[1:3]; tg = [a.split(':') for a in sys.argv[3:]]
C = dict(alcor=(201.30739, 54.98783), mizar=(200.98246, 54.92525), mizarE=(200.98246, 54.92525))[tag]
idir = dict(alcor='img', mizar='img_mizar', mizarE='img_mizarE')[tag]
ims = dict(mizarE=[('J15', 2015.048), ('J17', 2017.470), ('K19', 2019.455), ('H23', 2023.367)], alcor=[('J15', 2015.048), ('J17', 2017.470), ('K19', 2019.455), ('H23', 2023.367)], mizar=[('J15', 2015.048), ('K19', 2019.455), ('H23', 2023.367)])[tag]
cd = np.cos(np.radians(C[1]))
g = pd.read_csv(f'{F}/dl/cat/gaia_{tag.replace("mizarE", "mizar")}_7p8am.csv')
def fit(im, x0, y0, hw=6):
    ix, iy = int(round(x0)), int(round(y0))
    s = im[iy-hw:iy+hw+1, ix-hw:ix+hw+1]
    if ix-hw < 0 or iy-hw < 0 or s.shape != (2*hw+1, 2*hw+1) or not np.isfinite(s).all(): return None
    yy, xx = np.mgrid[-hw:hw+1, -hw:hw+1]
    def mod(p): a, x, y, sg, b0, bx, by = p; return a*np.exp(-((xx-x)**2+(yy-y)**2)/(2*sg**2)) + b0 + bx*xx + by*yy
    b = np.median(np.r_[s[0], s[-1], s[:, 0], s[:, -1]])
    p0 = [s.max()-b, x0-ix, y0-iy, 1.2, b, 0, 0]
    try:
        r = least_squares(lambda p: (mod(p)-s).ravel(), p0, bounds=([0, -3, -3, 0.5, -np.inf, -np.inf, -np.inf], [np.inf, 3, 3, 4, np.inf, np.inf, np.inf]))
    except Exception: return None
    J = r.jac; res = r.fun; dof = res.size-7; s2 = (res**2).sum()/dof
    try: cov = np.linalg.inv(J.T@J)*s2
    except Exception: return None
    a, x, y, sg = r.x[:4]
    return dict(x=ix+x, y=iy+y, ex=np.sqrt(cov[1, 1]), ey=np.sqrt(cov[2, 2]), amp=a, sig=sg, snr=a/np.sqrt(s2), flux=2*np.pi*a*sg**2)
def basis(x, y):
    u, v = (x-NX/2)/(NX/2), (y-NY/2)/(NY/2)
    return np.c_[np.ones_like(u), u, v, u*u, u*v, v*v, u**3, u*u*v, u*v*v, v**3]
rows = []
for b, yr in ims:
    h = fits.open(f'{F}/dl/{idir}/{tag}_{b}_e3.fits'); im = h[1].data.astype(float); w = WCS(h[1].header); NY, NX = im.shape
    dt = yr-2017.5
    gg = g[(g.phot_g_mean_mag > 15) & (g.phot_g_mean_mag < 20.5) & ~(g.parallax > 5) & (g.ruwe.fillna(1) < 1.4)].copy()
    gg['ra_e'] = gg.ra + gg.pmra.fillna(0)*dt/3.6e6/cd; gg['de_e'] = gg.dec + gg.pmdec.fillna(0)*dt/3.6e6
    gg['xi'] = (gg.ra_e-C[0])*cd*3600; gg['eta'] = (gg.de_e-C[1])*3600
    gg = gg[np.hypot(gg.xi, gg.eta) > 40]
    if tag == 'mizarE': gg = gg  # Gaia file covers 7.8' around Mizar; refs restricted to image footprint by the fit
    px, py = w.world_to_pixel_values(gg.ra_e.values, gg.de_e.values)
    R = []
    for k in range(len(gg)):
        f = fit(im, px[k], py[k])
        if f and f['snr'] > 8 and np.hypot(f['x']-px[k], f['y']-py[k]) < 2.5: R.append((f['x'], f['y'], gg.xi.values[k], gg.eta.values[k], f['ex']))
    R = np.array(R); ok = np.ones(len(R), bool)
    for it in range(4):
        X = basis(R[:, 0], R[:, 1])
        A, *_ = np.linalg.lstsq(X[ok], R[ok, 2:4], rcond=None)
        res = X@A - R[:, 2:4]; rr = np.hypot(*res.T); s = 1.4826*np.median(rr[ok]); ok = rr < 3*max(s, 0.03)
    rms = np.sqrt(np.mean(res[ok]**2, 0)); print(f'{b}: {ok.sum()} refs, tie rms per axis = {rms.round(3)} arcsec; tie error of mean frame ~{(rms/np.sqrt(ok.sum())).round(4)}')
    for name, *v in tg:
        xi0, eta0 = float(v[0]), float(v[1]); mux, muy = (float(v[2]), float(v[3])) if len(v) > 3 else (117.4, -22.2)
        ra = C[0] + (xi0 + mux*(yr-2015.048)/1000)/3600/cd; de = C[1] + (eta0 + muy*(yr-2015.048)/1000)/3600
        qx, qy = w.world_to_pixel_values(ra, de)
        f = fit(im, float(qx), float(qy))
        if f is None: print(name, b, 'fit fail'); continue
        xy = (basis(np.array([f['x']]), np.array([f['y']]))@A)[0]
        # pixel-scale: arcsec per px from A
        sc = 0.4
        e = np.hypot(np.hypot(f['ex'], f['ey'])/np.sqrt(2)*sc, rms.mean())  # centroid + tie floor (per-star tie scatter)
        rows.append(dict(name=name, band=b, yr=yr, xi=xy[0], eta=xy[1], err=e, snr=f['snr'], fwhm=2.355*f['sig']*sc, flux=f['flux']))
P = pd.DataFrame(rows); P = P[P.snr > 0]; pd.set_option('display.width', 200); print(P.round(4).to_string())
out = []
for name, q in P.groupby('name'):
    t = q.yr.values-2019; W = 1/q.err.values**2
    res = {}
    for ax in ['xi', 'eta']:
        A = np.c_[np.ones(len(t)), t]; Cv = np.linalg.inv(A.T@(A*W[:, None])); p = Cv@(A.T@(W*q[ax].values))
        chi = (((q[ax].values - A@p)**2)*W).sum()
        res[ax] = (p[1]*1000, np.sqrt(Cv[1, 1])*1000, chi)
    out.append(dict(name=name, n=len(q), mux=res['xi'][0], emux=res['xi'][1], muy=res['eta'][0], emuy=res['eta'][1], chi2=res['xi'][2]+res['eta'][2], dof=2*len(q)-4))
O = pd.DataFrame(out); print(O.round(2).to_string())
P.to_csv(f'{F}/{tag}_imastrom_epochs.csv', index=False); O.to_csv(f'{F}/{tag}_imastrom_motion.csv', index=False)
