"""Own peak detection on halo-subtracted UHS stacks within RMAX of the host; link epochs at host-like motion vs static. usage: owndet.py F tag RMAX"""
import sys, numpy as np, pandas as pd
from astropy.io import fits; from astropy.wcs import WCS; import warnings; warnings.filterwarnings('ignore')
from scipy.ndimage import median_filter, gaussian_filter, maximum_filter, generic_filter
F, T, RMAX = sys.argv[1], sys.argv[2], float(sys.argv[3])
C = dict(alcor=(201.30739, 54.98783), mizar=(200.98246, 54.92525))[T]; idir = dict(alcor='img', mizar='img_mizar')[T]
PM = np.array([117.4, -22.2]) if T == 'alcor' else np.array([119.0, -26.0])
ims = dict(alcor=[('J15', 2015.048), ('J17', 2017.470), ('K19', 2019.455), ('H23', 2023.367)], mizar=[('J15', 2015.048), ('K19', 2019.455), ('H23', 2023.367)])[T]
cd = np.cos(np.radians(C[1])); g = pd.read_csv(f'{F}/dl/cat/gaia_{T}_7p8am.csv')
P = []
for b, yr in ims:
    h = fits.open(f'{F}/dl/{idir}/{T}_{b}_e3.fits')[1]; im = h.data.astype(float); w = WCS(h.header)
    sx, sy = map(float, w.world_to_pixel_values(*C)); r = int(RMAX/0.4)+30
    y0, x0 = max(int(sy)-r, 0), max(int(sx)-r, 0); sub = im[y0:int(sy)+r, x0:int(sx)+r]
    res = sub - median_filter(sub, size=15); sm = gaussian_filter(res, 1.1)
    sig = 1.4826*generic_filter(sm[::3, ::3], lambda v: np.median(np.abs(v-np.median(v))), size=9)
    sig = np.repeat(np.repeat(sig, 3, 0), 3, 1)[:sm.shape[0], :sm.shape[1]]
    snr = sm/sig; pk = (sm == maximum_filter(sm, size=5)) & (snr > 5)
    yy, xx = np.nonzero(pk)
    ra, de = w.pixel_to_world_values(xx+x0, yy+y0)
    xi = (ra-C[0])*cd*3600; eta = (de-C[1])*3600; R = np.hypot(xi, eta)
    # Gaia tie: median offset of matched background stars (zero-pm sources propagated)
    dt = yr-2017.5; gx = (g.ra-C[0])*cd*3600 + g.pmra.fillna(0)*dt/1000; ge = (g.dec-C[1])*3600 + g.pmdec.fillna(0)*dt/1000
    Dm = np.hypot(xi[:, None]-gx.values[None], eta[:, None]-ge.values[None]); j = Dm.argmin(1); dmin = Dm[np.arange(len(xi)), j]
    okr = (dmin < 0.8) & (R > 40) & (g.phot_g_mean_mag.values[j] > 15)
    off = np.median(np.c_[gx.values[j]-xi, ge.values[j]-eta][okr], 0) if okr.sum() > 3 else np.zeros(2)
    xi, eta = xi+off[0], eta+off[1]
    Dm = np.hypot(xi[:, None]-gx.values[None], eta[:, None]-ge.values[None]); dmin = Dm.min(1)
    s = (R > 6) & (R < RMAX)
    P.append(pd.DataFrame(dict(band=b, yr=yr, xi=xi[s], eta=eta[s], snr=snr[yy, xx][s], gaia=dmin[s] < 1.0, pa=np.degrees(np.arctan2(xi[s], eta[s])) % 360)))
    print(b, 'peaks', s.sum(), 'tie offset', off.round(3), 'n tie', okr.sum())
P = pd.concat(P, ignore_index=True); P.to_csv(f'{F}/{T}_owndet_peaks.csv', index=False)
# link: for each H23 (or K19) peak, look at J15 at comoving and static predicted positions
out = []
for late in ['H23', 'K19']:
    for early in ['J15', 'J17', 'K19']:
        if early == late or (late == 'K19' and early == 'K19'): continue
        A = P[P.band == early]; B = P[(P.band == late) & ~P.gaia]
        if not len(A) or not len(B): continue
        dt = B.yr.iloc[0]-A.yr.iloc[0]
        for _, r in B.iterrows():
            cx, ce = r.xi - PM[0]*dt/1000, r.eta - PM[1]*dt/1000
            dco = np.hypot(A.xi-cx, A.eta-ce).min(); dst = np.hypot(A.xi-r.xi, A.eta-r.eta).min()
            out.append(dict(late=late, early=early, xi=r.xi, eta=r.eta, R=np.hypot(r.xi, r.eta), pa=r.pa, snr=r.snr, d_comov=dco, d_static=dst, shift=np.hypot(*PM)*dt/1000))
O = pd.DataFrame(out)
O['comoving_only'] = (O.d_comov < 0.3) & (O.d_static > O.d_comov + 0.15)
O.to_csv(f'{F}/{T}_owndet_links.csv', index=False); pd.set_option('display.width', 220); pd.set_option('display.max_rows', 200)
c = O[O.comoving_only].sort_values('R'); print('co-moving-only links:', len(c)); print(c.round(2).to_string())
# group by position
