# Review check (post hoc, not in the rule): samplings that match DR3's counts (24 astrometric transits, 13 visibility
# periods) by dropping one single-transit visit and adding one transit that is empty in DR4 (NSL candidate angles).
import sys, os
sys.path.insert(0, sys.argv[1])
import vsim
from vsim import window, visits, draws, predict, summarize, TM, trs, o, DR3, DR4, DR3_WIN, nsl_scan_angles, pf_al, jyear
S3 = window(TM, DR3_WIN)
D400, nr = draws(400, 4242, 'corr7')
groups = visits(S3)
empties = [t for t in trs if t['n_used'] == 0]
cand = []
for t in empties:
    jd = t['t_mean_all']
    cand.append([dict(t=jd, psi=c, pf=pf_al(jd, c, o['ra'], o['dec']), yr=jyear(jd)) for c in nsl_scan_angles(jd, o['ra'], o['dec'])])
print('visits', len(groups), 'sizes', [len(g) for g in groups])
for gi, g in enumerate(groups):
    if len(g) != 1: continue
    keep = [s for s in S3 if s['t'] not in g]
    for ci, cs in enumerate(cand):
        for c in cs:
            samp = keep + [c]
            nv = len(visits(samp))
            s = summarize(predict(samp, D400), DR3, DR4)
            print('drop visit %d (%.3f) add %.3f psi %4.0f: ntr %d nvis %d z %+.2f %+.2f %+.2f aen50 %.2f verdict %s' % (
                gi, jyear(g[0]), c['yr'], c['psi'], len(samp), nv, s['parallax']['z'], s['pmra']['z'], s['pmdec']['z'], s['aen'][50], s['verdict']))
