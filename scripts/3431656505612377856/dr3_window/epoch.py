"""epoch.py: reader of note 7's DR4 epoch astrometry (copy in src/). Same parsing and CCD selection as note 7's orbit_refit.py /
fold_test.py (used_by_agis_al CCD observations with finite abscissa, error and scan angle). Units (memory note
reference_dr4_bulk_cdn_epoch_data and the note-7 code): obs_time_tcb in ns since J2010.0 (JD 2455197.5, TCB), obs_time_bary_corr in ns,
scan_pos_angle in degrees, centroid_pos_al and centroid_pos_error_al in mas, parallax_factor_al per transit.
Along-scan model (DR4 data model, as in note 7): w = sin(theta) (dra* + pmra t) + cos(theta) (ddec + pmdec t) + parallax * f_AL."""
import numpy as np
from astropy.io.votable import parse_single_table
NS_DAY = 86400e9
JD2010 = 2455197.5
JD2017_5 = 2457936.875
F = lambda x: np.ma.filled(np.ma.asarray(x).astype('float64'), np.nan)


def load(path):
    tab = parse_single_table(path).to_table()
    ccd = {k: [] for k in ('t_yr', 'jd_bary', 'jd_obs', 'th', 'fal', 'w', 'sw', 'tid', 'used')}
    tr = []
    for r in tab:
        tt, a, ww, s = F(r['obs_time_tcb']), F(r['scan_pos_angle']), F(r['centroid_pos_al']), F(r['centroid_pos_error_al'])
        used = np.ma.filled(np.ma.asarray(r['used_by_agis_al']), False).astype(bool)
        bc = float(r['obs_time_bary_corr']); fal = float(r['parallax_factor_al']); tid = int(r['transit_id'])
        fin = np.isfinite(ww) & np.isfinite(s) & np.isfinite(a) & np.isfinite(tt)
        for k in range(len(ww)):
            if fin[k]:
                ccd['t_yr'].append((tt[k] + bc) / (365.25 * NS_DAY) - 7.5)
                ccd['jd_bary'].append(JD2010 + (tt[k] + bc) / NS_DAY); ccd['jd_obs'].append(JD2010 + tt[k] / NS_DAY)
                ccd['th'].append(a[k]); ccd['fal'].append(fal); ccd['w'].append(ww[k]); ccd['sw'].append(s[k]); ccd['tid'].append(tid)
                ccd['used'].append(bool(used[k]))
        fu = fin & used
        sel = fu if fu.any() else fin
        if not sel.any():
            tr.append(dict(tid=tid, n_fin=0, n_used=0, jd_obs=JD2010 + np.nanmean(tt) / NS_DAY if np.isfinite(tt).any() else np.nan,
                           jd_bary=np.nan, th=np.nan, fal=fal, w=np.nan, w_used=np.nan, sw=np.nan)); continue
        thr = np.radians(a[sel])
        th_mean = np.degrees(np.arctan2(np.mean(np.sin(thr)), np.mean(np.cos(thr))))
        tr.append(dict(tid=tid, n_fin=int(fin.sum()), n_used=int(fu.sum()), jd_obs=JD2010 + np.mean(tt[sel]) / NS_DAY,
                       jd_bary=JD2010 + (np.mean(tt[sel]) + bc) / NS_DAY, th=th_mean, fal=fal,
                       w=float(np.mean(ww[sel])), w_used=float(np.mean(ww[fu])) if fu.any() else np.nan,
                       sw=float(np.sqrt(np.mean(s[sel] ** 2)) / np.sqrt(sel.sum()))))
    ccd = {k: np.array(v) for k, v in ccd.items()}
    import pandas as pd
    return tab, ccd, pd.DataFrame(tr)
