# Build CCD-level and transit-level tables from the DR4 epoch file (own code, pure python).
import math, os
from vparse import read_votable, finite

HERE = os.path.dirname(os.path.abspath(__file__))
EPOCH = os.path.join(HERE, '..', 'data', 'EPOCH_ASTROMETRY_DR4_3431656505612377856.xml')
JD_ORIGIN = 2455197.5          # TIMESYS timeorigin (J2010.0), TCB
NS_PER_DAY = 86400e9
JD2016 = 2457389.0             # J2016.0
JD2017_5 = 2457936.875         # J2017.5 = 2451545 + 17.5*365.25
DR3_WIN = (2456863.9375, 2457901.86389)
DR2_WIN = (2456863.9375, 2457531.5)


def jd_of(ns):
    return JD_ORIGIN + ns / NS_PER_DAY


def load(path=EPOCH):
    fields, tsys, rows = read_votable(path)
    assert abs(float(tsys['timeorigin']) - JD_ORIGIN) < 1e-9 and tsys['timescale'] == 'TCB'
    ccd = []
    transits = []
    for it, r in enumerate(rows):
        ts = r['obs_time_tcb'] or []
        psi = r['scan_pos_angle'] or []
        w = r['centroid_pos_al'] or []
        s = r['centroid_pos_error_al'] or []
        u = r['used_by_agis_al'] or []
        bc = r['obs_time_bary_corr']
        pf = r['parallax_factor_al']
        tr = dict(i=it, transit_id=r['transit_id'], ra0=r['ra0'], dec0=r['dec0'], pf=pf if finite(pf) else None,
                  bc_days=(bc / NS_PER_DAY) if finite(bc) else None, aen=r['agis_source_excess_noise'],
                  t_all=[jd_of(x) for x in ts], n_ccd=len(ts), ccd=[])
        for k in range(len(ts)):
            ok = (k < len(w) and k < len(psi) and k < len(s) and k < len(u) and finite(w[k]) and finite(psi[k])
                  and finite(s[k]) and u[k] is True and finite(pf))
            rec = dict(tr=it, k=k, t=jd_of(ts[k]), psi=psi[k] if k < len(psi) else None,
                       w=w[k] if k < len(w) else None, s=s[k] if k < len(s) else None,
                       used=bool(u[k]) if k < len(u) and u[k] is not None else False, ok=ok, pf=pf)
            tr['ccd'].append(rec)
            if ok:
                ccd.append(rec)
        tr['n_used'] = sum(1 for c in tr['ccd'] if c['ok'])
        if tr['t_all']:
            tr['t_mean_all'] = sum(tr['t_all']) / len(tr['t_all'])
        else:
            tr['t_mean_all'] = None
        transits.append(tr)
    return ccd, transits


def transit_means(transits, use_bary=False):
    """One abscissa per transit: mean over used CCDs (equal weights); time = mean used-CCD time;
    scan angle = circular mean of used CCD angles (they differ by < 0.01 deg within a transit)."""
    out = []
    for tr in transits:
        cs = [c for c in tr['ccd'] if c['ok']]
        if not cs:
            continue
        n = len(cs)
        t = sum(c['t'] for c in cs) / n
        if use_bary and tr['bc_days'] is not None:
            t += tr['bc_days']
        sx = sum(math.sin(math.radians(c['psi'])) for c in cs)
        cx = sum(math.cos(math.radians(c['psi'])) for c in cs)
        psi = math.degrees(math.atan2(sx, cx))
        w = sum(c['w'] for c in cs) / n
        # error of the mean of CCD values (formal)
        s = math.sqrt(sum(c['s'] ** 2 for c in cs)) / n
        out.append(dict(i=tr['i'], t=t, psi=psi, pf=tr['pf'], w=w, s=s, n=n, transit_id=tr['transit_id']))
    return out


def jyear(jd):
    return 2000.0 + (jd - 2451545.0) / 365.25
