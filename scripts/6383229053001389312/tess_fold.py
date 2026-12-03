"""tess_fold.py - SPOC 2-min PDCSAP for TIC 318606698: flare clip, per-sector median detrend (1-d running median), fold on DR4
AstroSpectroSB1 P and ephemeris; report flux at predicted conjunctions (companion in front: nu = 90-omega; behind: 270-omega)
and a box scan over all phases (durations 1-4 h) at the DR4 period. DR4 times: days from BJD_TCB 2457936.875 (J2017.5)."""
import sys, glob, numpy as np, pandas as pd
from astropy.io import fits
D = sys.argv[1]
o = pd.read_csv(f'{D}/data/dr4_nss_two_body_orbit.csv'); o = o[o.solution_type == 'AstroSpectroSB1'].iloc[0]
P, e, w, Tp = o.period, o.eccentricity, np.radians(o.arg_periastron), o.t_periastron + 2457936.875 - 2457000  # BTJD
def t_of_nu(nu):
    E = 2*np.arctan(np.sqrt((1-e)/(1+e))*np.tan(nu/2)); M = E - e*np.sin(E); return Tp + (M % (2*np.pi))/(2*np.pi)*P
Tc_front, Tc_back = t_of_nu(np.pi/2 - w), t_of_nu(3*np.pi/2 - w)
T, F, S = [], [], []
rows = []
for f in sorted(glob.glob(f'{D}/data/tess_raw/*_lc.fits')):
    h = fits.open(f); d = h[1].data; sec = h[0].header['SECTOR']
    m = (d['QUALITY'] == 0) & np.isfinite(d['PDCSAP_FLUX']) & np.isfinite(d['TIME'])
    t, fl = d['TIME'][m], d['PDCSAP_FLUX'][m]/np.nanmedian(d['PDCSAP_FLUX'][m])
    s = pd.Series(fl, index=t)
    # running median over 1 d (720 cadences of 2 min)
    trend = s.rolling(721, center=True, min_periods=50).median().values
    r = fl/trend; mad = 1.4826*np.nanmedian(np.abs(r - np.nanmedian(r)))
    ok = (r < 1 + 3*mad)          # clip flares (one-sided)
    # also drop 20 min after each flagged flare point
    bad = np.where(~ok)[0]; keep = ok.copy()
    for b in bad: keep[b:b+10] = False
    flares = np.sum(np.diff(np.concatenate([[0], (r > 1 + 5*mad).astype(int)])) == 1)
    rows.append(dict(sector=sec, n=m.sum(), rms_ppm=mad*1e6, n_flare_events_5sig=flares, span=f'{t.min():.1f}-{t.max():.1f}'))
    T.append(t[keep]); F.append(r[keep]); S.append(np.full(keep.sum(), mad))
T, F, S = map(np.concatenate, (T, F, S)); print(pd.DataFrame(rows).to_string(index=False))
print(f'DR4 ephemeris: P {P:.5f} d, Tp(BTJD) {Tp:.3f}; T_front(BTJD) {Tc_front:.3f}; T_back {Tc_back:.3f}; phase sep {((Tc_back-Tc_front)/P)%1:.3f}')
nP_end = (T.max() - Tc_front)/P; print(f'cycles from DR4 Tp to last TESS point: {nP_end:.0f}; ephemeris sigma there ~ {np.hypot(o.t_periastron_error, nP_end*o.period_error):.2f} d')
ph = ((T - Tc_front)/P + 0.5) % 1 - 0.5   # phase 0 = companion in front
out = []
for lab, p0 in [('front(transit)', 0.0), ('back(occultation)', ((Tc_back-Tc_front)/P + 0.5) % 1 - 0.5)]:
    for win in [0.01, 0.03]:
        m = np.abs(((ph - p0 + 0.5) % 1) - 0.5) < win
        out.append(f'{lab} |dphase|<{win}: n {m.sum()}, mean depth {1e6*(1-np.mean(F[m])):.0f} ppm +- {1e6*np.std(F[m])/np.sqrt(max(m.sum(),1)):.0f}')
print('\n'.join(out))
# box scan at fixed P
best = []
for dur_h in [1, 2, 3, 4]:
    w_ph = dur_h/24/P
    for c in np.arange(-0.5, 0.5, w_ph/4):
        m = np.abs(((ph - c + 0.5) % 1) - 0.5) < w_ph/2
        if m.sum() < 20: continue
        dep = 1 - np.mean(F[m]); err = np.std(F)/np.sqrt(m.sum()); best.append((dep/err, dep*1e6, dur_h, c, m.sum()))
b = sorted(best, reverse=True)
print('top box SNRs at DR4 P (snr, depth ppm, dur h, phase, n):'); [print(f'  {x[0]:.1f} {x[1]:.0f} {x[2]} {x[3]:+.3f} {x[4]}') for x in b[:5]]
print('noise floor: overall std ppm', np.std(F)*1e6, 'n', len(F))
pd.DataFrame(dict(btjd=T, flux=F, phase_front=ph)).to_csv(f'{D}/data/tess_detrended_folded.csv', index=False)
