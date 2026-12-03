"""Multi-epoch UHS motion search. usage: motion.py <target alcor|mizar> <F dir>"""
import sys, numpy as np, pandas as pd
T, F = sys.argv[1], sys.argv[2]
C = dict(alcor=(201.30739, 54.98783), mizar=(200.98246, 54.92525))[T]
CTRL = (201.30792, 54.99695)
PM_HOST = np.array([117.4, -22.2])  # long-term pm of Alcor (mas/yr); Mizar ~ (+119,-26) similar
if T == 'mizar': PM_HOST = np.array([119.0, -26.0])
d = pd.read_csv(f'{F}/dl/wsa/det_{T}_6p6am.csv')
g = pd.read_csv(f'{F}/dl/cat/gaia_{T}_7p8am.csv')
d = d[(d.aperMag3 > 5) & (d.aperMag3 < 30)].copy()
d['yr'] = 2000 + (d.mjdObs - 51544.5) / 365.25
d['band'] = d.filterID.map({3: 'J', 4: 'H', 5: 'K'})
r0, d0 = np.radians(C)
def tp(ra, de):
    ra, de = np.radians(ra), np.radians(de)
    cc = np.sin(de)*np.sin(d0) + np.cos(de)*np.cos(d0)*np.cos(ra-r0)
    xi = np.cos(de)*np.sin(ra-r0)/cc; eta = (np.sin(de)*np.cos(d0) - np.cos(de)*np.sin(d0)*np.cos(ra-r0))/cc
    return np.degrees(xi)*3600, np.degrees(eta)*3600
d['xi'], d['eta'] = tp(d.ra.values, d.dec.values)
g['xi0'], g['eta0'] = tp(g.ra.values, g.dec.values)
g['pmra_u'] = g.pmra.fillna(0); g['pmdec_u'] = g.pmdec.fillna(0)
g['sep'] = np.hypot(g.xi0, g.eta0)
cx, ce = tp(np.array([CTRL[0]]), np.array([CTRL[1]]))
# reference stars: background, not near the host, not the control
ref = g[(g.phot_g_mean_mag > 14.5) & (g.phot_g_mean_mag < 20.8) & ~(g.parallax > 5) & (g.sep > 25) & (g.ruwe.fillna(1) < 1.4)
        & (np.hypot(g.xi0-cx[0], g.eta0-ce[0]) > 2)]
rows = []; resid = []
d['xc'] = np.nan; d['ec'] = np.nan; d['gaia_id'] = 0; d['gaia_sep'] = np.nan
for (mf, ext), f in d.groupby(['multiframeID', 'extNum']):
    ep = f.yr.iloc[0]; dt = ep - 2017.5
    gx = g.xi0 + g.pmra_u*dt/1000; ge = g.eta0 + g.pmdec_u*dt/1000
    # nearest Gaia for every detection
    D = np.hypot(f.xi.values[:, None]-gx.values[None], f.eta.values[:, None]-ge.values[None])
    j = D.argmin(1); dm = D[np.arange(len(f)), j]
    rx = ref.index
    use = np.isin(g.index.values[j], rx) & (dm < 1.0)
    X = np.c_[f.xi.values, f.eta.values, np.ones(len(f))]
    ok = use.copy(); nref = ok.sum()
    if nref < 8:
        A = None; print(f'frame {mf}/{ext}: only {nref} refs -> offset only')
    for it in range(5):
        if nref < 8:
            off = np.median(np.c_[gx.values[j[ok]]-f.xi.values[ok], ge.values[j[ok]]-f.eta.values[ok]], 0) if ok.sum() else np.zeros(2)
            P = np.c_[f.xi.values+off[0], f.eta.values+off[1]]; break
        A, *_ = np.linalg.lstsq(X[ok], np.c_[gx.values[j[ok]], ge.values[j[ok]]], rcond=None)
        P = X @ A
        rr = np.hypot(P[:, 0]-gx.values[j], P[:, 1]-ge.values[j])
        s = 1.4826*np.median(rr[ok]); ok = use & (rr < max(3*s, 0.15))
    d.loc[f.index, 'xc'] = P[:, 0]; d.loc[f.index, 'ec'] = P[:, 1]
    D2 = np.hypot(P[:, 0][:, None]-gx.values[None], P[:, 1][:, None]-ge.values[None])
    j2 = D2.argmin(1); dm2 = D2[np.arange(len(f)), j2]
    d.loc[f.index, 'gaia_sep'] = dm2; d.loc[f.index, 'gaia_id'] = np.where(dm2 < 1.0, g.source_id.values[j2], 0)
    for k in np.where(ok)[0]:
        resid.append(dict(mf=mf, ext=ext, band=f.band.iloc[0], yr=ep, mag=f.aperMag3.values[k], xerr=f.xErr.values[k], dx=P[k, 0]-gx.values[j2[k]], de=P[k, 1]-ge.values[j2[k]], G=g.phot_g_mean_mag.values[j2[k]]))
    rows.append(dict(mf=mf, ext=ext, band=f.band.iloc[0], yr=round(ep, 3), ndet=len(f), nref=int(ok.sum()), rms_x=np.std(P[ok, 0]-gx.values[j[ok]]) if ok.sum() else np.nan, rms_e=np.std(P[ok, 1]-ge.values[j[ok]]) if ok.sum() else np.nan))
fr = pd.DataFrame(rows); print(fr.to_string()); fr.to_csv(f'{F}/{T}_frames_astrom.csv', index=False)
R = pd.DataFrame(resid); R.to_csv(f'{F}/{T}_gaia_resid.csv', index=False)
# error model per band: sigma_1d(mag) = sqrt(floor^2 + (k*xErr*0.4)^2); fit floor,k by matching normalized residuals
em = {}
for b, r in R.groupby('band'):
    best = None
    for fl in np.arange(0.01, 0.10, 0.005):
        for k in np.arange(0.5, 3.0, 0.05):
            s = np.sqrt(fl**2 + (k*r.xerr*0.4)**2)
            z = np.r_[r.dx/s, r.de/s]
            # robust: require normalized std ~1 for bright and faint halves
            br = r.mag < r.mag.median()
            sb = np.std(np.r_[(r.dx/s)[br], (r.de/s)[br]]); sf = np.std(np.r_[(r.dx/s)[~br], (r.de/s)[~br]])
            c = (sb-1)**2 + (sf-1)**2
            if best is None or c < best[0]: best = (c, fl, k)
    em[b] = best[1:]
    bins = np.arange(12, 21, 1.0); r = r.copy(); r['mb'] = pd.cut(r.mag, bins)
    print(f'band {b}: floor={best[1]:.3f}" k={best[2]:.2f}  (N={len(r)})'); print(r.groupby('mb', observed=True).agg(n=('dx', 'size'), rms_x=('dx', 'std'), rms_e=('de', 'std'), med_xerr_as=('xerr', lambda x: 0.4*np.median(x))).round(3).to_string())
d['sig'] = [np.sqrt(em[b][0]**2 + (em[b][1]*x*0.4)**2) for b, x in zip(d.band, np.maximum(d.xErr, d.yErr))]
d.to_csv(f'{F}/{T}_det_calibrated.csv', index=False)
# merge per band (frames of same band within days)
M = []
for b, f in d.groupby('band'):
    f = f.sort_values('sig'); used = np.zeros(len(f), bool); xs, es = f.xc.values, f.ec.values
    for i in range(len(f)):
        if used[i]: continue
        m = (~used) & (np.hypot(xs-xs[i], es-es[i]) < 0.6); used |= m
        w = 1/f.sig.values[m]**2
        M.append(dict(band=b, yr=np.average(f.yr.values[m], weights=w), xi=np.average(xs[m], weights=w), eta=np.average(es[m], weights=w), sig=1/np.sqrt(w.sum()), mag=np.average(f.aperMag3.values[m], weights=w), magerr=f.aperMag3Err.values[m].min(),
                      cls=f['class'].values[m][0], pp=int(np.bitwise_or.reduce(f.ppErrBits.values[m])), nfr=int(m.sum()), gaia_id=f.gaia_id.values[m][0], gaia_sep=f.gaia_sep.values[m].min(), objIDs=';'.join(map(str, f.objID.values[m]))))
M = pd.DataFrame(M); M['sep_host'] = np.hypot(M.xi, M.eta)
M.to_csv(f'{F}/{T}_epoch_merged.csv', index=False)
print(M.groupby('band').agg(n=('xi', 'size'), yr=('yr', 'median'), nogaia=('gaia_id', lambda x: (x == 0).sum())))
# pair linking across bands/epochs
out = []
E = {b: M[M.band == b].reset_index(drop=True) for b in 'JKH'}
for a, b in [('J', 'K'), ('J', 'H'), ('K', 'H')]:
    A, B = E[a], E[b]
    D = np.hypot(A.xi.values[:, None]-B.xi.values[None], A.eta.values[:, None]-B.eta.values[None])
    for i, j in zip(*np.where(D < 2.5)):
        dt = B.yr[j]-A.yr[i]
        mu = np.array([B.xi[j]-A.xi[i], B.eta[j]-A.eta[i]])/dt*1000
        s = np.hypot(A.sig[i], B.sig[j])/dt*1000
        out.append(dict(pair=a+b, i=i, j=j, xi=A.xi[i], eta=A.eta[i], sep_host=A.sep_host[i], mag_a=A.mag[i], mag_b=B.mag[j], col=A.mag[i]-B.mag[j], dt=dt, mux=mu[0], muy=mu[1], sig_mu=s,
                        chi_host=np.hypot(*(mu-PM_HOST))/np.hypot(s, 10), chi_zero=np.hypot(*mu)/s, gaia_a=A.gaia_id[i], gaia_b=B.gaia_id[j], gsep_a=A.gaia_sep[i], pp_a=A.pp[i], pp_b=B.pp[j], cls_a=A.cls[i], cls_b=B.cls[j]))
P = pd.DataFrame(out)
P.to_csv(f'{F}/{T}_pairs.csv', index=False)
pd.set_option('display.width', 250)
# positive control
for p in ['JK', 'JH', 'KH']:
    q = P[(P.pair == p) & (np.hypot(P.xi-cx[0]-0, P.eta-ce[0]) < 1.5)]
    print('CONTROL', p, q[['xi', 'eta', 'mag_a', 'mag_b', 'mux', 'muy', 'sig_mu', 'chi_host', 'chi_zero', 'gaia_a']].round(2).to_string())
c = P[(P.chi_host < 3) & (P.chi_zero > 3)]
print('co-moving pairs (all):', len(c)); print(c.sort_values('sep_host').round(3).to_string())
