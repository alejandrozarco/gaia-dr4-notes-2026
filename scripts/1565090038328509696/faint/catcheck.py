"""Screen CatWISE2020, PS1 DR2, SDSS (and LS/unWISE if present) around the host for red / co-moving non-Gaia objects. usage: catcheck.py F tag"""
import sys, os, numpy as np, pandas as pd
F, T = sys.argv[1:3]
C = dict(alcor=(201.30739, 54.98783), mizar=(200.98246, 54.92525))[T]; cd = np.cos(np.radians(C[1]))
PM = np.array([117.4, -22.2]) if T == 'alcor' else np.array([119.0, -26.0])
CTRL = ((201.30792-C[0])*cd*3600, (54.99695-C[1])*3600)
g = pd.read_csv(f'{F}/dl/cat/gaia_{T}_7p8am.csv'); L = pd.read_csv(f'{F}/{T}_linked_motion.csv')
def tpl(ra, de, yr):
    return (ra-C[0])*cd*3600, (de-C[1])*3600
def gaia_d(xi, eta, yr):
    dt = yr-2017.5; gx = (g.ra-C[0])*cd*3600+g.pmra.fillna(0)*dt/1000; ge = (g.dec-C[1])*3600+g.pmdec.fillna(0)*dt/1000
    D = np.hypot(np.asarray(xi)[:, None]-gx.values[None], np.asarray(eta)[:, None]-ge.values[None]); return D.min(1)
def uhs_d(xi, eta):
    D = np.hypot(np.asarray(xi)[:, None]-L.xi.values[None], np.asarray(eta)[:, None]-L.eta.values[None]); j = D.argmin(1); return D.min(1), j
pd.set_option('display.width', 250); pd.set_option('display.max_rows', 100)
rep = []
# CatWISE2020 (epoch ~2015.4; pm in arcsec/yr)
f = f'{F}/dl/cat/{T}_catwise.csv'
if os.path.exists(f):
    c = pd.read_csv(f); c['xi'], c['eta'] = tpl(c.ra, c.dec, 2015.4); c['R'] = np.hypot(c.xi, c.eta)
    c['gd'] = gaia_d(c.xi, c.eta, 2015.4); c['ud'], j = uhs_d(c.xi, c.eta)
    c['pmx'], c['pmy'] = c.pmra*1000, c.pmdec*1000; c['spm'] = np.hypot(c.sigpmra, c.sigpmdec)/np.sqrt(2)*1000
    c['chi_host'] = np.hypot(c.pmx-PM[0], c.pmy-PM[1])/np.hypot(c.spm, 10); c['chi_zero'] = np.hypot(c.pmx, c.pmy)/c.spm
    c['w12'] = c.w1mpro-c.w2mpro
    print(f'CatWISE2020: {len(c)} rows within 6.6\'; with cc_flags clean (0000): {(c.cc_flags == "0000").sum()}; median pm error {c.spm.median():.0f} mas/yr')
    print('control recovered in CatWISE? nearest row to control:', round(float(np.hypot(c.xi-CTRL[0], c.eta-CTRL[1]).min()), 2), '"')
    q = c[(c.chi_host < 3) & (c.chi_zero > 3)]
    print('CatWISE rows with pm consistent with host and >3 sigma from zero:', len(q)); print(q[['xi', 'eta', 'R', 'w1mpro', 'w2mpro', 'w12', 'pmx', 'pmy', 'spm', 'cc_flags', 'ab_flags', 'gd', 'ud']].round(2).sort_values('R').to_string())
    q2 = c[(c.w12 > 0.6) & (c.gd > 2) & (c.w2snr > 5)]
    print('CatWISE W1-W2>0.6, W2 S/N>5, no Gaia within 2":', len(q2)); print(q2[['xi', 'eta', 'R', 'w1mpro', 'w2mpro', 'w12', 'pmx', 'pmy', 'spm', 'cc_flags', 'ab_flags', 'gd', 'ud']].round(2).sort_values('R').to_string())
    c.to_csv(f'{F}/{T}_catwise_screen.csv', index=False)
f = f'{F}/dl/cat/{T}_ps1.csv'
if os.path.exists(f):
    p = pd.read_csv(f); p = p.replace(-999, np.nan); p['xi'], p['eta'] = tpl(p.raMean, p.decMean, 2012.0); p['R'] = np.hypot(p.xi, p.eta)
    print(f'\nPS1 DR2 mean: {len(p)} rows; nDetections>=3: {(p.nDetections >= 3).sum()}; rows within 60" of host: {(p.R < 60).sum()}')
    print('rows per annulus:', pd.cut(p.R, [0, 20, 40, 90, 180, 400]).value_counts().sort_index().to_dict())
    p['gd'] = gaia_d(p.xi, p.eta, 2012.0); p['ud'], j = uhs_d(p.xi, p.eta)
    p['J'] = L.J.values[j]; p['zmJ'] = p.zMeanPSFMag-p.J; p['ymJ'] = p.yMeanPSFMag-p.J
    print('control in PS1:', p.loc[np.hypot(p.xi-CTRL[0], p.eta-CTRL[1]).idxmin(), ['xi', 'eta', 'nDetections', 'zMeanPSFMag', 'yMeanPSFMag', 'iMeanPSFMag']].to_dict())
    good = p[(p.nDetections >= 3) & (p.gd > 1.5) & (p.ud < 1.5)]
    q = good[(good.zmJ > 2.3) | (good.ymJ > 1.6) | (good.iMeanPSFMag.isna() & good.yMeanPSFMag.notna())]
    print('PS1 (nDet>=3) matched to UHS (<1.5") w/o Gaia, red z-J>2.3 or y-J>1.6 or y without i:', len(q)); print(q[['xi', 'eta', 'R', 'nDetections', 'iMeanPSFMag', 'zMeanPSFMag', 'yMeanPSFMag', 'J', 'zmJ', 'ymJ', 'ud']].round(2).sort_values('R').to_string())
f = f'{F}/dl/cat/{T}_sdss.csv'
if os.path.exists(f):
    s = pd.read_csv(f); s['xi'], s['eta'] = tpl(s.ra, s.dec, 2003.0); s['R'] = np.hypot(s.xi, s.eta)
    s['gd'] = gaia_d(s.xi, s.eta, 2003.0); s['ud'], j = uhs_d(s.xi, s.eta); s['J'] = L.J.values[j]
    print(f'\nSDSS DR17 PhotoPrimary: {len(s)} rows; min R {s.R.min():.0f}"; annuli:', pd.cut(s.R, [0, 20, 40, 90, 180, 400]).value_counts().sort_index().to_dict())
    q = s[(s.psfMag_i-s.psfMag_z > 1.5) & (s.gd > 1.5)]
    print('SDSS i-z>1.5 w/o Gaia:', len(q)); print(q[['xi', 'eta', 'R', 'type', 'psfMag_i', 'psfMag_z', 'psfMagErr_z', 'clean', 'J', 'ud']].round(2).to_string())
for nm in ['ls10', 'ls9']:
    f = f'{F}/dl/cat/{T}_{nm}.csv'
    if not os.path.exists(f): print(f'\n{nm}: not available'); continue
    d = pd.read_csv(f); d['xi'], d['eta'] = tpl(d.ra, d.dec, 2017.0); d['R'] = np.hypot(d.xi, d.eta)
    d['z'] = 22.5-2.5*np.log10(d.flux_z.clip(lower=1e-3)); d['W2'] = 22.5-2.5*np.log10(d.flux_w2.clip(lower=1e-3))
    d['gd'] = gaia_d(d.xi, d.eta, 2017.0); d['ud'], j = uhs_d(d.xi, d.eta); d['J'] = L.J.values[j]; d['zmJ'] = d.z-d.J
    print(f'\n{nm}: {len(d)} rows; annuli:', pd.cut(d.R, [0, 20, 40, 90, 180, 400]).value_counts().sort_index().to_dict(), '; maskbits!=0 fraction', round((d.maskbits != 0).mean(), 2))
    print('control:', d.loc[np.hypot(d.xi-CTRL[0], d.eta-CTRL[1]).idxmin(), ['xi', 'eta', 'type', 'z', 'J', 'maskbits']].to_dict())
    q = d[(d.gd > 1.5) & (d.type == 'PSF') & (((d.ud < 1.5) & (d.zmJ > 2.3)) | ((d.flux_g*np.sqrt(1) < 0.3) & (d.flux_r < 0.3) & (d.z < 21.5)))]
    print(f'{nm} PSF w/o Gaia, z-J>2.3 (UHS matched) or z<21.5 with g,r undetected:', len(q)); print(q[['xi', 'eta', 'R', 'type', 'z', 'J', 'zmJ', 'W2', 'maskbits', 'ud']].round(2).sort_values('R').to_string())
