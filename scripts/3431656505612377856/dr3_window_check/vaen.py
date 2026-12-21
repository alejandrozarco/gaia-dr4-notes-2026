# Excess-noise checks (own code): real DR4 abscissae in the DR3 / DR2 windows, and an AGIS-like excess noise for the
# catalogue orbit plus simulated per-CCD noise, compared with the rule's noise-free AEN proxy.
import sys, os, math, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from vdata import load, transit_means, jyear, JD2016, JD2017_5, DR3_WIN, DR2_WIN
from vcore import wlsq, five_p_row, photocentre, along_scan, percentile
from vcat import orbit_row
from vsim import draws, el_of, DR3, DR2, DR4, window

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'out')
o = orbit_row()
ccd, trs = load()
TM = transit_means(trs)
f = open(os.path.join(OUT, 'vaen.txt'), 'w')


def P(s):
    f.write(s + '\n'); print(s)


def excess(r, s, dof):
    """epsilon with sum r^2/(s^2+eps^2) = dof (0 if chi2 <= dof)."""
    chi = lambda e: sum(rr * rr / (ss * ss + e * e) for rr, ss in zip(r, s))
    if chi(0.0) <= dof:
        return 0.0
    lo, hi = 0.0, 100.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if chi(mid) > dof:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def fit_eps(cs, y):
    rows = [five_p_row(c['t'], c['psi'], c['pf'], JD2016) for c in cs]
    s = [c['s'] for c in cs]
    # iterate weights 1/(s^2+eps^2)
    eps = 0.0
    for _ in range(30):
        x, cov, r, chi2 = wlsq(rows, y, [1 / (si * si + eps * eps) for si in s])
        e2 = excess(r, s, len(cs) - 5)
        if abs(e2 - eps) < 1e-4:
            eps = e2; break
        eps = e2
    x, cov, r, chi2 = wlsq(rows, y, [1 / (si * si + eps * eps) for si in s])
    chi2_0 = sum(rr * rr / (si * si) for rr, si in zip(r, s))
    return x, cov, eps, chi2_0


for name, win, ref in [('DR3', DR3_WIN, DR3), ('DR2', DR2_WIN, DR2)]:
    cs = [c for c in ccd if win[0] <= c['t'] <= win[1]]
    y = [c['w'] for c in cs]
    x, cov, eps, chi0 = fit_eps(cs, y)
    e = [math.sqrt(cov[i][i]) for i in range(5)]
    P('%s window, DR4 own CCD abscissae (n %d), 5p fit, weights 1/(s^2+eps^2): plx %.3f+-%.3f pmra %.3f+-%.3f pmdec %.3f+-%.3f; '
      'chi2(eps=0) %.1f for %d dof; excess noise eps %.2f mas | published %s: plx %.3f pmra %.3f pmdec %.3f AEN %.3f'
      % (name, len(cs), x[4], e[4], x[2], e[2], x[3], e[3], chi0, len(cs) - 5, eps, name, ref['parallax'], ref['pmra'], ref['pmdec'], ref['aen']))
    tm = window(TM, win)
    xt, covt, rt, _ = wlsq([five_p_row(t['t'], t['psi'], t['pf'], JD2016) for t in tm], [t['w'] for t in tm])
    proxy = math.sqrt(sum(v * v for v in rt) / (len(tm) - 5))
    P('   same window, transit means, equal weights: plx %.3f pmra %.3f pmdec %.3f; residual rms proxy (n/(n-5)) %.2f mas'
      % (xt[4], xt[2], xt[3], proxy))
    # orbit-subtracted residual scatter (how good are the formal CCD errors?)
    el = el_of(dict(a0=o['a0'], omega=o['omega'], Omega=o['Omega'], inc=o['inc'], e=o['e'], P=o['P'], Tp=o['Tp']))
    yo = []
    for c in cs:
        da, dd = photocentre(c['t'], el)
        yo.append(c['w'] - along_scan(da, dd, c['psi']))
    xo, covo, epso, chio = fit_eps(cs, yo)
    P('   catalogue orbit subtracted first: chi2(eps=0) %.1f for %d dof (ratio %.2f), eps %.2f mas; 5p plx %.3f pmra %.3f pmdec %.3f'
      % (chio, len(cs) - 5, chio / (len(cs) - 5), epso, xo[4], xo[2], xo[3]))

# simulation: AGIS-like eps from orbit + per-CCD Gaussian noise (DR4 sigma, optionally rescaled)
P('\nAGIS-like excess noise for the catalogue orbit + simulated per-CCD noise (400 corr7 draws, seed 4242; noise seed 5):')
D400, _ = draws(400, 4242, 'corr7')
rnd = random.Random(5)
for name, win, ref in [('DR3', DR3_WIN, DR3), ('DR2', DR2_WIN, DR2)]:
    cs = [c for c in ccd if win[0] <= c['t'] <= win[1]]
    for scale in (1.0, 0.85):
        eps_l = []; prox_l = []
        for d in D400:
            el = el_of(d)
            y = []
            for c in cs:
                da, dd = photocentre(c['t'], el)
                y.append(along_scan(da, dd, c['psi']) + rnd.gauss(0, c['s'] * scale))
            x, cov, eps, chi0 = fit_eps(cs, y)
            eps_l.append(eps)
        pz = sum(1 for e_ in eps_l if e_ == 0.0) / len(eps_l)
        P('   %s window (%d CCDs), noise = %.2f x DR4 centroid error: eps p2.5 %.2f p16 %.2f p50 %.2f p84 %.2f p97.5 %.2f; '
          'fraction eps=0: %.3f | published AEN %.3f'
          % (name, len(cs), scale, percentile(eps_l, 2.5), percentile(eps_l, 16), percentile(eps_l, 50), percentile(eps_l, 84),
             percentile(eps_l, 97.5), pz, ref['aen']))
f.close()
