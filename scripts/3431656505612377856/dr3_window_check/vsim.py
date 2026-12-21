# Independent re-implementation of the note-7 DR3-window test (rule.txt) plus break attempts.
# Pure python; own seed; conventions fixed by vconv.py (classical Thiele-Innes, Tp relative to J2017.5,
# w = da* sin psi + dd cos psi + plx * pf).
import sys, os, math, random, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from vdata import load, transit_means, jyear, JD2016, JD2017_5, JD_ORIGIN, DR3_WIN, DR2_WIN
from vcore import wlsq, five_p_row, ti_from_campbell, photocentre, along_scan, cholesky, percentile, XY, D2R
from vcat import orbit_row, corr_matrix
from vgeom import nsl_scan_angles, pf_al

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'out')
o = orbit_row()
ccd, trs = load()
TM = transit_means(trs)

DR3 = dict(parallax=6.527089122184153, parallax_error=1.0517796, pmra=86.59280306530125, pmra_error=1.243464,
           pmdec=-92.28431600842832, pmdec_error=0.8154663, aen=6.010952)
DR2 = dict(parallax=9.177863890054258, parallax_error=0.6615674373572301, pmra=80.35209423567278,
           pmra_error=1.8581290523768774, pmdec=-117.61905720173024, pmdec_error=1.5800693849354666, aen=0.0)
DR4 = dict(parallax=o['parallax'], parallax_error=o['parallax_error'], pmra=o['pmra'], pmra_error=o['pmra_error'],
           pmdec=o['pmdec'], pmdec_error=o['pmdec_error'])
BIAS = -0.04764151534158488   # DR4 tentative_parallax_bias

ORB_ORDER = ['a0', 'omega', 'Omega', 'inc', 'e', 'P', 'Tp']     # decoded (vcorr.py), slots 5..11
CF = corr_matrix(o['corr'], 12)
AST_ERR = [None, None, o['parallax_error'], o['pmra_error'], o['pmdec_error']]
ra_err_deg = o['ra_error'] / 3.6e6 / math.cos(o['dec'] * D2R); dec_err_deg = o['dec_error'] / 3.6e6


def draws(n, seed, mode='corr7'):
    """mode corr7: MVN of the 7 orbital parameters (decoded 7x7 block); indep: independent normals;
    full12: MVN of all 12 (DR4 ra, dec, plx, pmra, pmdec + orbit)."""
    rnd = random.Random(seed)
    mu7 = [o[k] for k in ORB_ORDER]
    sd7 = [o[k + '_error'] for k in ORB_ORDER]
    if mode == 'full12':
        mu = [o['ra'], o['dec'], o['parallax'], o['pmra'], o['pmdec']] + mu7
        sd = [ra_err_deg, dec_err_deg, o['parallax_error'], o['pmra_error'], o['pmdec_error']] + sd7
        Cm = CF
    elif mode == 'corr7':
        mu, sd = mu7, sd7
        Cm = [[CF[5 + i][5 + j] for j in range(7)] for i in range(7)]
    else:
        mu, sd = mu7, sd7
        Cm = [[1.0 if i == j else 0.0 for j in range(7)] for i in range(7)]
    L = cholesky(Cm)
    out = []
    nrefl = 0
    for _ in range(n):
        g = [rnd.gauss(0, 1) for _ in mu]
        x = [mu[i] + sd[i] * sum(L[i][k] * g[k] for k in range(i + 1)) for i in range(len(mu))]
        d = dict(zip(ORB_ORDER, x[-7:]))
        if mode == 'full12':
            d.update(dict(ra=x[0], dec=x[1], parallax=x[2], pmra=x[3], pmdec=x[4]))
        if d['e'] < 0:          # reflect: (-e, omega, Tp) == (e, omega+180, Tp+P/2)
            d['e'] = -d['e']; d['omega'] += 180.0; d['Tp'] += d['P'] / 2; nrefl += 1
        d['e'] = min(d['e'], 0.98)
        out.append(d)
    return out, nrefl


def el_of(d, tp_ref=JD2017_5):
    A, B, F, G = ti_from_campbell(d['a0'], d['inc'], d['omega'], d['Omega'])
    return dict(P=d['P'], e=d['e'], Tp_abs=tp_ref + d['Tp'], A=A, B=B, F=F, G=G)


def predict(samp, dset, tref=JD2016, conv='classical', tp_ref=JD2017_5, weights=None):
    """samp: list of dicts with t, psi, pf. Returns per-draw (dplx, dpmra, dpmdec, aen_proxy, draw)."""
    rows = [five_p_row(s['t'], s['psi'], s['pf'], tref) for s in samp]
    n = len(samp)
    res = []
    for d in dset:
        el = el_of(d, tp_ref)
        y = []
        for s in samp:
            da, dd = photocentre(s['t'], el, conv)
            y.append(along_scan(da, dd, s['psi']))
        x, cov, r, chi2 = wlsq(rows, y, weights)
        if weights is None:
            aen = math.sqrt(sum(v * v for v in r) / (n - 5))
        else:
            sw = sum(weights)
            aen = math.sqrt(sum(w * v * v for w, v in zip(weights, r)) / sw * n / (n - 5))
        res.append((x[4], x[2], x[3], aen, d))
    return res


def summarize(res, obs, ref, extra_var=None, full12=False, label=''):
    keys = ['parallax', 'pmra', 'pmdec']
    out = dict(label=label, n=len(res))
    zs = []; z0s = []
    for k, key in enumerate(keys):
        if full12:
            vals = [r[4][key] + r[k] for r in res]     # predicted catalogue value (DR4 draw + orbit term)
            o_ = obs[key]
        else:
            vals = [r[k] for r in res]
            o_ = obs[key] - ref[key]
        p = {q: percentile(vals, q) for q in (2.5, 16, 50, 84, 97.5)}
        half = 0.5 * (p[84] - p[16])
        if full12:
            den = math.sqrt(obs[key + '_error'] ** 2 + half ** 2 + 0.05 ** 2)
            den0 = math.sqrt(obs[key + '_error'] ** 2 + ref[key + '_error'] ** 2 + 0.05 ** 2)
            z0 = (obs[key] - ref[key]) / den0
        else:
            den = math.sqrt(obs[key + '_error'] ** 2 + ref[key + '_error'] ** 2 + half ** 2 + 0.05 ** 2)
            den0 = math.sqrt(obs[key + '_error'] ** 2 + ref[key + '_error'] ** 2 + 0.05 ** 2)
            z0 = o_ / den0
        z = (o_ - p[50]) / den
        out[key] = dict(p=p, obs=o_, den=den, z=z, z0=z0)
        zs.append(z); z0s.append(z0)
    a = [r[3] for r in res]
    pa = {q: percentile(a, q) for q in (2.5, 5, 16, 50, 84, 97.5)}
    out['aen'] = pa
    band = (pa[2.5] / 2, pa[97.5] * 2)
    aen_obs = obs['aen']
    S = all(abs(z) <= 3 for z in zs) and band[0] <= aen_obs <= band[1]
    C = any(abs(z) > 5 for z in zs) or (pa[50] >= 0.5 and aen_obs < 0.25 * pa[5])
    out['verdict'] = 'C' if C else ('S' if S else 'N')
    out['band'] = band
    out['chi2'] = sum(z * z for z in zs)
    return out


def show(s, f):
    f.write('%s  [n draws %d]\n' % (s['label'], s['n']))
    for key in ['parallax', 'pmra', 'pmdec']:
        d = s[key]; p = d['p']
        f.write('   d_%-8s pred p2.5 %8.3f p16 %8.3f p50 %8.3f p84 %8.3f p97.5 %8.3f | obs %8.3f den %.3f z %+.2f (z0 %+.2f)\n' %
                (key, p[2.5], p[16], p[50], p[84], p[97.5], d['obs'], d['den'], d['z'], d['z0']))
    pa = s['aen']
    f.write('   AEN proxy p2.5 %.3f p5 %.3f p16 %.3f p50 %.3f p84 %.3f p97.5 %.3f; band [%.3f, %.3f]; chi2 %.2f; verdict %s\n' %
            (pa[2.5], pa[5], pa[16], pa[50], pa[84], pa[97.5], s['band'][0], s['band'][1], s['chi2'], s['verdict']))


def window(tm, win):
    return [t for t in tm if win[0] <= t['t'] <= win[1]]


def visits(samp, gap=4.0):
    ts = sorted(s['t'] for s in samp)
    groups = [[ts[0]]]
    for t in ts[1:]:
        if t - groups[-1][-1] > gap:
            groups.append([t])
        else:
            groups[-1].append(t)
    return groups


if __name__ == '__main__':
    f = open(os.path.join(OUT, 'vsim.txt'), 'w')

    class Tee:
        def write(self, s):
            f.write(s); sys.stdout.write(s)
    T = Tee()
    S3 = window(TM, DR3_WIN)
    S2 = window(TM, DR2_WIN)
    allin3 = [t for t in trs if t['t_mean_all'] and DR3_WIN[0] <= t['t_mean_all'] <= DR3_WIN[1]]
    allin2 = [t for t in trs if t['t_mean_all'] and DR2_WIN[0] <= t['t_mean_all'] <= DR2_WIN[1]]
    T.write('DR3 window: %d transits in file, %d usable, %d used CCDs, visits (4-d gap) %d, span %.1f d (%.3f-%.3f)\n' %
            (len(allin3), len(S3), sum(s['n'] for s in S3), len(visits(S3)), max(s['t'] for s in S3) - min(s['t'] for s in S3),
             jyear(min(s['t'] for s in S3)), jyear(max(s['t'] for s in S3))))
    T.write('   DR3 row: matched_transits 26, astrometric_matched_transits 24, visibility_periods_used 13, n_obs_al 208\n')
    T.write('DR2 window: %d transits in file, %d usable, %d used CCDs, visits (4-d gap) %d\n' %
            (len(allin2), len(S2), sum(s['n'] for s in S2), len(visits(S2))))
    T.write('   DR2 row: astrometric_matched_observations 14, visibility_periods_used 9, n_obs_al 120 (119 good)\n')
    T.write('   nearest usable transit to the DR3 window edges: %.1f d after start, %.1f d before end\n' %
            (min(s['t'] for s in S3) - DR3_WIN[0], DR3_WIN[1] - max(s['t'] for s in S3)))
    T.write('   DR3 scan angles mod 180: %s\n' % ' '.join('%.0f' % (s['psi'] % 180) for s in sorted(S3, key=lambda x: x['psi'] % 180)))

    results = {}
    D400, nr = draws(400, 4242, 'corr7')
    T.write('\nDraws: corr7, 400, seed 4242, e<0 reflected in %d draws\n' % nr)
    s = summarize(predict(S3, D400), DR3, DR4, label='PRIMARY (rule): 24 DR3-window transits, transit means, equal weights, corr7, tref J2016.0')
    show(s, T); results['primary'] = s

    D4k, nr4 = draws(4000, 777, 'corr7')
    s = summarize(predict(S3, D4k), DR3, DR4, label='primary with 4000 draws (seed 777)')
    show(s, T); results['primary_4000'] = s

    # ---- break attempts ----
    T.write('\n--- break attempts on the primary ---\n')
    s = summarize(predict(S3, D400, tref=JD2017_5), DR3, DR4, label='5p reference epoch J2017.5 instead of J2016.0')
    show(s, T); results['tref2017.5'] = s
    s = summarize(predict(S3, D400, tref=JD_ORIGIN), DR3, DR4, label='5p reference epoch J2010.0')
    show(s, T); results['tref2010'] = s

    Dind, _ = draws(400, 4242, 'indep')
    s = summarize(predict(S3, Dind), DR3, DR4, label='independent orbit draws (correlations ignored)')
    show(s, T); results['indep'] = s

    D12, nr12 = draws(4000, 99, 'full12')
    s = summarize(predict(S3, D12), DR3, DR4, full12=True,
                  label='full 12x12 draws: predicted DR3 = DR4 5p draw + orbit term (DR4-orbit correlation propagated), sigma_DR3 only')
    show(s, T); results['full12'] = s

    # CCD level
    ccd3 = [dict(t=c['t'], psi=c['psi'], pf=c['pf'], s=c['s']) for c in ccd if DR3_WIN[0] <= c['t'] <= DR3_WIN[1]]
    s = summarize(predict(ccd3, D400), DR3, DR4, label='CCD level (%d used CCDs), equal weights' % len(ccd3))
    show(s, T); results['ccd_eq'] = s
    s = summarize(predict(ccd3, D400, weights=[1 / c['s'] ** 2 for c in ccd3]), DR3, DR4,
                  label='CCD level, weights 1/sigma^2 (DR4 centroid errors)')
    show(s, T); results['ccd_w'] = s
    # barycentric times
    TMb = transit_means(trs, use_bary=True)
    s = summarize(predict(window(TMb, DR3_WIN), D400), DR3, DR4, label='barycentric-corrected transit times')
    show(s, T); results['bary'] = s

    # conventions (to show their size)
    s = summarize(predict(S3, D400, conv='swapped'), DR3, DR4, label='WRONG convention: dRA* = A X + F Y, dDec = B X + G Y (task-quoted formula)')
    show(s, T); results['conv_swapped'] = s
    s = summarize(predict(S3, D400, tp_ref=JD2016), DR3, DR4, label='WRONG Tp reference: t_periastron relative to J2016.0')
    show(s, T); results['tp2016'] = s
    s = summarize(predict(S3, D400, conv='flipped'), DR3, DR4, label='WRONG sign: orbit flipped')
    show(s, T); results['flipped'] = s

    # parallax bias
    T.write('\nparallax bias (DR4 tentative_parallax_bias %.4f): the orbit term does not depend on it; observed d_parallax:\n' % BIAS)
    for name, dr4p in [('as rule (no correction)', DR4['parallax']), ('DR4 corrected (plx - bias)', DR4['parallax'] - BIAS),
                       ('sign error (plx + bias)', DR4['parallax'] + BIAS),
                       ('both corrected, DR3 zero point -0.03 assumed', DR4['parallax'] - BIAS)]:
        dr3p = DR3['parallax'] + (0.03 if 'both' in name else 0.0)
        d = results['primary']['parallax']
        z = ((dr3p - dr4p) - d['p'][50]) / d['den']
        T.write('   %-45s obs %.3f z %+.2f\n' % (name, dr3p - dr4p, z))

    # extra transits: the two DR4-empty transits with NSL candidate angles
    T.write('\n--- the two transits that are empty in DR4 (NSL-geometry scan angles; pf from own ephemeris) ---\n')
    empties = [t for t in trs if t['n_used'] == 0]
    cand = []
    for t in empties:
        jd = t['t_mean_all']
        cs = nsl_scan_angles(jd, o['ra'], o['dec'])
        cand.append([dict(t=jd, psi=c, pf=pf_al(jd, c, o['ra'], o['dec']), yr=jyear(jd)) for c in cs])
        T.write('   %.3f: candidates %s\n' % (jyear(jd), ', '.join('psi %.1f pf %+.3f' % (c, pf_al(jd, c, o['ra'], o['dec'])) for c in cs)))
    for i in range(2):
        for j in range(2):
            extra = [cand[0][i], cand[1][j]]
            lab = '+ empties (%s psi %.0f, %s psi %.0f)' % ('%.3f' % extra[0]['yr'], extra[0]['psi'], '%.3f' % extra[1]['yr'], extra[1]['psi'])
            s = summarize(predict(S3 + extra, D400), DR3, DR4, label='DR3 window 26 transits ' + lab)
            show(s, T); results['dr3_plus_%d%d' % (i, j)] = s
            s = summarize(predict(S2 + extra, D400), DR2, DR4, label='RUN D (DR2 window) 14 transits ' + lab)
            show(s, T); results['D_plus_%d%d' % (i, j)] = s
    s = summarize(predict(S2, D400), DR2, DR4, label='RUN D as the test agent ran it: DR2 window, 12 usable transits')
    show(s, T); results['D12'] = s

    # leave one visit out (primary)
    T.write('\n--- leave one visit out (primary sampling) ---\n')
    vg = visits(S3)
    tally = {}
    for g in vg:
        keep = [s_ for s_ in S3 if not (g[0] - 1e-6 <= s_['t'] <= g[-1] + 1e-6)]
        s = summarize(predict(keep, D400), DR3, DR4, label='')
        tally[s['verdict']] = tally.get(s['verdict'], 0) + 1
        T.write('   drop visit %.3f (%d tr): z %+.2f %+.2f %+.2f  AEN p50 %.2f  verdict %s\n' %
                (jyear(g[0]), len(g), s['parallax']['z'], s['pmra']['z'], s['pmdec']['z'], s['aen'][50], s['verdict']))
    T.write('   tally %s\n' % tally)
    json.dump(results, open(os.path.join(OUT, 'vsim.json'), 'w'), indent=1, default=lambda x: str(x))
