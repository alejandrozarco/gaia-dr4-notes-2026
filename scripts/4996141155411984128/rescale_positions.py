"""rescale_positions.py DATA_FOLDER [--mode axis|filter|one] [--write] [--out FILE]
Makes the position table of the note (01_positions.csv) and the table of reductions 1 and 2 (03_...) from the positions as measured per band
(file 11), the NACO north (file 12) and the pixel scale of the NACO S13 camera measured on star clusters against Gaia DR4.
  one    one scale for all filters, 13.260 mas per pixel on the detector
  filter one scale per filter
  axis   one scale per filter and per detector axis, with the skew of the axes (used in the note)
Without --write the table is only printed. The omc columns are filled by fit_orbit.py --omc."""
import sys, csv, argparse, numpy as np
SX = {'J': 13.2207, 'H': 13.2419, 'Ks': 13.2524}  # instrument scale at the place of the pair on the detector, mas per pixel, along columns (x)
SY = {'J': 13.2504, 'H': 13.2716, 'Ks': 13.2821}  # the same along rows (y)
MEAN = {'J': 13.2353, 'H': 13.2565, 'Ks': 13.267}  # root of the determinant
SKEW = 0.153  # angle between the axes minus 90 deg
ONE = 13.26
ENIGHT = 0.005 / 13.25  # error of the scale in one night (fraction)

def rows(fn):
    return list(csv.DictReader((l for l in open(fn) if l[0] != '#')))

def matrix(b):
    """pixel (x along columns, y along rows) to sky (east, north) with the rotator at 0 and the mean direction of the axes along north"""
    k = np.radians(SKEW / 2)
    y = k
    x = -np.pi / 2 - k
    return np.array([[SX[b] * np.sin(x), SY[b] * np.sin(y)], [SX[b] * np.cos(x), SY[b] * np.cos(y)]])

def rescale(sep, pa, band, used, posang, sky, mode):
    if mode == 'one':
        return (sep * ONE * sky / used, pa)
    if mode == 'filter':
        return (sep * MEAN[band] * sky / used, pa)
    p = np.radians(pa - posang)
    d = sep / used * np.array([-np.sin(p), np.cos(p)])
    v = matrix(band) @ d * sky
    return (float(np.hypot(*v)), float((np.degrees(np.arctan2(*v)) + posang) % 360))

def mean(q, n, scatter):
    q = np.array(q)
    w, u = (q[:, 1] ** (-2), q[:, 3] ** (-2))
    r, p = ((w * q[:, 0]).sum() / w.sum(), (u * q[:, 2]).sum() / u.sum())
    a, b = (w.sum() ** (-0.5), u.sum() ** (-0.5))
    if scatter and n > 1:
        a *= max(1, ((w * (q[:, 0] - r) ** 2).sum() / (n - 1)) ** 0.5)
        b *= max(1, ((u * (q[:, 2] - p) ** 2).sum() / (n - 1)) ** 0.5)
    return (r, a, p, b)
PROG = {53285: '074.C-0407(A)', 53386: '074.C-0407(B)', 53699: '076.C-0151(A)', 53709: '076.C-0151(B)', 53915: '077.C-0405(A)', 53935: '077.C-0405(B)', 53992: '077.C-0405(B)', 54050: '078.C-0357(A)', 54270: '079.C-0487(A)', 54352: '079.C-0487(B)', 54627: '381.C-0383(A)', 54703: '381.C-0383(B)'}

def table(D, mode):
    B = rows(D + '/11_positions_by_band.csv')
    N = np.array([[float(r[k]) for k in ('mjd', 'north_deg', 'sky_factor')] for r in rows(D + '/12_naco_north_and_sky_factor.csv')])
    O = []
    key = lambda m: m if m > 55000 else round(m * 2) / 2
    f = lambda v: float(v) if v else np.nan
    for k in sorted({key(float(r['mjd'])) for r in B if r['reduction'] == '3'}):
        g = [r for r in B if r['reduction'] == '3' and key(float(r['mjd'])) == k]
        h = [r for r in B if r['reduction'] == '4' and key(float(r['mjd'])) == k]
        c = g[0]['camera']
        s13 = 'S13' in c
        m = np.mean([float(r['mjd']) for r in g])
        nn = sky = 0
        if s13:
            j = np.argmin(abs(N[:, 0] - m))
            nn, sky = N[j, 1:]
            gap = abs(N[j, 0] - m)

        def one(r):
            s, p = (float(r['sep_mas']), float(r['pa_deg']))
            if s13:
                s, p = rescale(s, p, r['band'], float(r['scale_used']), float(r['posang_deg']), sky, mode)
            return [s, f(r['e_sep']), p, f(r['e_pa'])]
        q = [one(r) for r in g]
        r3, e3, p3, b3 = mean(q, len(q), True)
        night = int(m)
        note = ''
        if 'NICMOS' in c or night == 54627:
            e3 = max(e3, min((x[1] for x in q)))
            b3 = max(b3, min((x[3] for x in q)))
        if s13:
            p3 += nn
            b3 = np.hypot(b3, 0.03 if gap < 0.6 else 0.15)
        r4 = p4 = np.nan
        if h:
            q = np.array([one(r) for r in h])
            if s13:
                q[:, 1] = np.hypot(q[:, 1], 0.15)
                q[:, 3] = np.hypot(q[:, 3], 0.1)
                r4, _, p4, _ = mean(q, len(q), False)
                p4 += nn
            else:
                r4, p4 = (q[0, 0], q[0, 2])
        if h:
            r, p = ((r3 + r4) / 2, (p3 + p4) / 2)
            er, ep, n = (np.hypot(max(e3, 0.1), abs(r3 - r4) / 2), np.hypot(b3, abs(p3 - p4) / 2), 2)
        else:
            r, p, er, ep, n = (r3, p3, e3, b3, 1)
        er = np.hypot(er, 0.25)
        if s13:
            er = np.hypot(er, ENIGHT * r)
        if 'HRC' in c:
            er = max(er, 0.5)
        if night == 54627:
            er, ep, note = (3.0, 8.0, 'side lobe of the star image on this night; weak')
        if night in (53386, 53709):
            note = 'weak night; Ks only; one reduction'
        if 'S27' in c:
            note = 'measured after the orbit was known; not independent support'
        if 'NICMOS' in c:
            note = 'binary near detector edge' if m > 53000 else 'coarse pixels (76 mas)'
        P = '091.C-0714(A)' if 'S27' in c else PROG[night] if s13 else 'HST 9990' if 'HRC' in c else 'HST 9485' if m < 52600 else 'HST 10143'
        O.append(dict(mjd=m, sep=r, e_sep=er, pa=p, e_pa=ep, n=n, r3=r3, p3=p3, r4=r4, p4=p4, north=nn if s13 else np.nan, camera=c, programme=P, note=note))
    return O

def table12(D):
    """reductions 1 and 2: header scale and header north, mean of H and Ks; brought to the same scale and north as the rest"""
    N = np.array([[float(r[k]) for k in ('mjd', 'north_deg', 'sky_factor')] for r in rows(D + '/12_naco_north_and_sky_factor.csv')])
    O = []
    for r in rows(D + '/03_positions_reductions_1_2.csv'):
        m = float(r['mjd'])
        s0, p0 = (r['sep_header_scale'], r['pa_header_north'])
        s, p = (float(s0), float(p0))
        if m > 53270:
            n, sky = N[np.argmin(abs(N[:, 0] - m)), 1:]
            q = [rescale(s, p, b, 13.26 if m < 53600 else 13.27, 33.8, sky, 'axis') for b in ('H', 'Ks')]
            s, p = np.mean(q, 0)
            p += n
        O.append(','.join([r['reduction'], r['mjd'], '%.2f' % s, r['e_sep'], '%.2f' % p, r['e_pa'], s0, p0]))
    return O
HEAD03 = '# Reductions 1 and 2 of (largely) the same frames, one position per night (mean of H and Ks for NACO). Used only for the spread of the mass.\n# sep_mas, pa_deg: with the same NACO scale and north as file 01 (rescale_positions.py). sep_header_scale, pa_header_north: as measured, with the scale in the frame headers (13.26 to January 2005, 13.27 mas per pixel later) and the header north.\nreduction,mjd,sep_mas,e_sep,pa_deg,e_pa,sep_header_scale,pa_header_north\n'
HEAD = '# GJ 1001BC: position of the fainter star (C) from the brighter star (B). PA east of north, ICRS, 0-360 deg.\n# sep_mas, pa_deg: mean of n_red reductions of the same frames, with the measured NACO S13 pixel scale per filter and detector axis (about 13.24 in J, 13.26 in H, 13.27 in Ks, mas per pixel on the sky). Made by rescale_positions.py from files 11 and 12.\n# e_sep, e_pa: per epoch, with the difference between reductions, the scale error of one night (0.04 %) and a floor of 0.25 mas (0.5 mas for ACS/HRC).\n# Not in the errors: common pixel scale (NACO S13 0.05 %, NACO S27 0.2 %, HRC 0.04 %, NICMOS 0.3 % assumed); common north (S13 0.1 deg after correction, S27 0.4 deg, HRC 0.02 deg, NICMOS 0.3 deg assumed).\n# north_corr: added to the header angle, from GJ 1001A and BC in NACO S27 frames within a day; already in all angles here. r3, r4 = third and fourth reduction, after the same corrections.\n# omc_sep, omc_pa: measured minus fitted orbit, with the fitted scale and north terms.\n'
COL = 'date_ut,mjd,sep_mas,e_sep,pa_deg,e_pa,n_red,sep_r3,pa_r3,sep_r4,pa_r4,north_corr_deg,omc_sep,omc_pa,camera,programme,note'

def day(m):
    from datetime import date, timedelta
    return (date(1858, 11, 17) + timedelta(days=int(m))).isoformat()

if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('data')
    ap.add_argument('--mode', default='axis')
    ap.add_argument('--write', action='store_true')
    ap.add_argument('--out')
    a = ap.parse_args()
    D = a.data
    T = table(D, a.mode)
    z = lambda v, n=2: '' if not np.isfinite(v) else '%.*f' % (n, v)
    L = [','.join([day(t['mjd']), '%.4f' % t['mjd'], z(t['sep']), z(t['e_sep']), z(t['pa']), z(t['e_pa']), str(t['n']), z(t['r3']), z(t['p3']), z(t['r4']), z(t['p4']), z(t['north']), '', '', t['camera'], t['programme'], t['note']]) for t in T]
    s = HEAD + COL + '\n' + '\n'.join(L) + '\n'
    if a.write:
        t = HEAD03 + '\n'.join(table12(D)) + '\n'
        open(D + '/03_positions_reductions_1_2.csv', 'w').write(t)
    if a.write or a.out:
        open(a.out or D + '/01_positions.csv', 'w').write(s)
    else:
        print(s)
