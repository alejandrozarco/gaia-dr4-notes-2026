"""Steps 2-3 (prereg out/prereg.txt): timing models (d) none, (a) LTTE, (b) N-body physical, (c)/(c2)/(c636) sinusoids, on the timing sets
T_P (primary), T_P+G, T_O, T_P120; db/dt map; verdict rule. usage: s3_fit.py WORK NBODY_NPZ [NBODY_NPZ ...]"""
import os
for v in ['OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS']: os.environ[v] = '1'
import sys, json
import numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

W = sys.argv[1]; NB = sys.argv[2:]
RJ = json.load(open(f'{W}/data/F00283.json')); P_L = RJ['real']['P']; T0_L = RJ['real']['T0']
yr = lambda t: 2000 + (np.asarray(t) + 2457000 - 2451544.5) / 365.25
out = []
def log(s=''):
    print(s, flush=True); out.append(s)

S1P = json.load(open(f'{W}/out/s1_times_P.json')); S1O = json.load(open(f'{W}/out/s1_times_O.json'))


FLOOR = json.load(open(os.environ['S3_FLOOR'])) if os.environ.get('S3_FLOOR') else None   # prereg_addendum_1 error floor [d]
SUF = '_floor' if FLOOR else ''


def tess_set(S, only_short=False):
    def ee(x):
        if FLOOR is None: return x['err']
        f = FLOOR['short'] if x['exptime'] <= 200 else FLOOR['long']
        return float(np.hypot(x['err'], f))
    r = [(x['epoch'], x['tc'], ee(x), 'TESS') for x in S['tess'] if (not only_short or x['exptime'] <= 200) and np.isfinite(x['err']) and not x['edge']]
    return r


def ground_set(S):
    g = {}
    for x in S['ground']:
        if not x['use']: continue
        g.setdefault((x['epoch'], x['tel']), []).append((x['tc_A1'], x['err_A1']))
    r = []
    for (ep, tel), v in g.items():
        t = np.array([a for a, _ in v]); e = np.array([b for _, b in v]); w = 1 / e ** 2
        r.append((ep, float((t * w).sum() / w.sum()), float(1 / np.sqrt(w.sum())), 'ground'))
    return r


SETS = {'T_P': tess_set(S1P), 'T_P+G': tess_set(S1P) + ground_set(S1P), 'T_O': tess_set(S1O), 'T_P120': tess_set(S1P, True)}
for k_, v_ in SETS.items():
    v_.sort()
    log(f'errors: {"adopted + floor " + str({kk: round(vv * 1440, 2) for kk, vv in FLOOR.items() if kk in ("short", "long")}) + " min" if FLOOR else "adopted (prereg)"}') if k_ == 'T_P' else None
    log(f'set {k_}: N {len(v_)} (ground {sum(1 for x in v_ if x[3] == "ground")})')

# ---------------- N-body load
NBD = {}
for f in NB:
    z = np.load(f)
    for key in z.files:
        if key.startswith('d') and '_' in key:
            di, name = key.split('_', 1); NBD.setdefault(int(di[1:]), {})[name] = z[key]
    phis = z['phis']; br = z['branch']
draws = sorted(NBD); log(f'N-body draws loaded: {len(draws)} (nominal 0 present: {0 in NBD})')
nom = NBD[0]; eps_nb = nom['eps']


def wlin(X, y, e):
    w = 1 / e ** 2; A = X * np.sqrt(w)[:, None]; c, *_ = np.linalg.lstsq(A, y * np.sqrt(w), rcond=None)
    r = (y - X @ c) / e; return float((r ** 2).sum()), c


def fit_set(name):
    D = SETS[name]; n = np.array([x[0] for x in D]); t = np.array([x[1] for x in D]); e = np.array([x[2] for x in D]); N = len(n)
    X0 = np.c_[np.ones(N), n - 30.]
    R = {}
    c2, c = wlin(X0, t, e); R['d'] = dict(chi2=c2, k=2, c=c)
    # (a) LTTE (nominal Kepler a1 from masses; also a0/parallax scale)
    j = n - eps_nb[0]; lt = nom['LT'][0][j]
    for lab, sc in (('a', 1.0), ('a_a0plx', 0.2592 / float(nom['a1']))):
        c2, c = wlin(X0, t - sc * lt, e); R[lab] = dict(chi2=c2, k=2, amp_min=float(np.ptp(sc * lt) * 1440 / 2))
    # (b) N-body per config, per draw
    chib = {}
    for di in draws:
        T = NBD[di]['T'][:, j]
        y = t[None, :] - T
        ok = np.all(np.isfinite(y), 1)
        w = 1 / e ** 2; A = X0 * np.sqrt(w)[:, None]; pinv = np.linalg.pinv(A)
        Y = np.where(np.isfinite(y), y, 0) * np.sqrt(w)[None, :]
        C = Y @ pinv.T; res = Y - C @ A.T; cc = (res ** 2).sum(1); cc[~ok] = np.inf
        chib[di] = cc
    cb = chib[0]; ib = int(np.argmin(cb))
    R['b'] = dict(chi2=float(cb[ib]), k=4, ib=ib, chi_all=cb, chib=chib)
    # extra (not prereg): free amplitude scale of the best nominal N-body TTV
    T = nom['T'][ib, j]; c2, c = wlin(X0, t, e)
    Tl = T - np.polyval(np.polyfit(n, T, 1), n)
    c2s, cs = wlin(np.c_[X0, Tl], t, e); R['b_scale'] = dict(chi2=c2s, alpha=float(cs[2]))
    # best-scale over all configs
    best = (np.inf, None, None)
    for ic in range(len(cb)):
        T = nom['T'][ic, j]
        if not np.all(np.isfinite(T)): continue
        Tl = T - np.polyval(np.polyfit(n, T, 1), n)
        c2s, cs = wlin(np.c_[X0, Tl], t, e)
        if c2s < best[0]: best = (c2s, ic, cs[2])
    R['b_freescale'] = dict(chi2=best[0], ic=best[1], alpha=float(best[2]), k=5)
    # (c) sinusoids
    Ps = np.exp(np.linspace(np.log(50), np.log(3000), 3000))
    def sfit(periods):
        X = [X0]
        for p in periods: X.append(np.c_[np.sin(2 * np.pi * t / p), np.cos(2 * np.pi * t / p)])
        return wlin(np.hstack(X), t, e)
    s1 = np.array([sfit([p])[0] for p in Ps]); s2 = np.array([sfit([p, p / 2])[0] for p in Ps])
    i1 = int(np.argmin(s1)); i2 = int(np.argmin(s2))
    R['c'] = dict(chi2=float(s1[i1]), k=5, P=float(Ps[i1]), scan=s1)
    R['c2'] = dict(chi2=float(s2[i2]), k=7, P=float(Ps[i2]), scan=s2)
    c2, c = sfit([636.45, 318.225]); R['c636'] = dict(chi2=c2, k=6, amps=[float(np.hypot(c[2], c[3]) * 1440), float(np.hypot(c[4], c[5]) * 1440)])
    R['Ps'] = Ps; R['N'] = N; R['n'] = n; R['t'] = t; R['e'] = e; R['src'] = [x[3] for x in D]
    # scaling
    mods = ['d', 'a', 'b', 'c', 'c2', 'c636']
    bic = {m: R[m]['chi2'] + R[m]['k'] * np.log(N) for m in mods}
    mb = min(bic, key=bic.get); s2_ = max(1.0, R[mb]['chi2'] / (N - R[mb]['k']))
    R['scale2'] = s2_; R['scale_model'] = mb
    R['bic_raw'] = bic; R['bic_sc'] = {m: R[m]['chi2'] / s2_ + R[m]['k'] * np.log(N) for m in mods}
    return R


def interval_P(Ps, scan, s2, d=4.0):
    sc = scan / s2; i = int(np.argmin(sc)); ok = sc - sc[i] <= d
    # contiguous region around min
    lo = i
    while lo > 0 and ok[lo - 1]: lo -= 1
    hi = i
    while hi < len(Ps) - 1 and ok[hi + 1]: hi += 1
    return Ps[lo], Ps[hi]


cosim = nom['cosim']; im = np.degrees(np.arccos(cosim)); phd = np.degrees(phis)
OBS = {'T_P': (S1P['bline']['p'][1], np.sqrt(S1P['bline']['C'][1][1])), 'T_O': (S1O['bline']['p'][1], np.sqrt(S1O['bline']['C'][1][1]))}
OBS['T_P+G'] = OBS['T_P']; OBS['T_P120'] = (S1P['bline120']['p'][1], np.sqrt(S1P['bline120']['C'][1][1]))
if FLOOR and 'bobs' in FLOOR: OBS.update({k_: tuple(v_) for k_, v_ in FLOOR['bobs'].items()})   # floored b-slope (addendum 1)
RES = {}; VERD = {}
for name in SETS:
    R = fit_set(name); RES[name] = R; N = R['N']
    log(f'\n===== {name}: N {N}; error scale s^2 = {R["scale2"]:.2f} (from model {R["scale_model"]}, chi2_nu of the lowest raw BIC)')
    log(f'{"model":7s} {"k":>2s} {"chi2_raw":>9s} {"BIC_raw":>9s} {"chi2_sc":>8s} {"BIC_sc":>8s}  notes')
    for m in ['d', 'a', 'b', 'c', 'c2', 'c636']:
        note = ''
        if m == 'a': note = f'LTTE half-ptp {R["a"]["amp_min"]:.2f} min (a0/plx scale: chi2 {R["a_a0plx"]["chi2"]:.1f})'
        if m == 'b': note = f'best phi {phd[R["b"]["ib"]]:.0f} deg branch {br[R["b"]["ib"]]:+.0f} i_m {im[R["b"]["ib"]]:.1f} deg'
        if m in ('c', 'c2'): note = f'P {R[m]["P"]:.1f} d (Delta chi2_sc<=4: {interval_P(R["Ps"], R[m]["scan"], R["scale2"])[0]:.0f}-{interval_P(R["Ps"], R[m]["scan"], R["scale2"])[1]:.0f} d)'
        if m == 'c636': note = f'amps {R[m]["amps"][0]:.1f}, {R[m]["amps"][1]:.1f} min'
        log(f'{m:7s} {R[m]["k"]:2d} {R[m]["chi2"]:9.1f} {R["bic_raw"][m]:9.1f} {R[m]["chi2"] / R["scale2"]:8.1f} {R["bic_sc"][m]:8.1f}  {note}')
    log(f'extra (not in prereg): best nominal N-body TTV with free amplitude factor alpha: alpha {R["b_scale"]["alpha"]:.2f} (chi2 {R["b_scale"]["chi2"]:.1f}); '
        f'best over all configs with free alpha: alpha {R["b_freescale"]["alpha"]:.2f} chi2 {R["b_freescale"]["chi2"]:.1f} (phi {phd[R["b_freescale"]["ic"]]:.0f}, br {br[R["b_freescale"]["ic"]]:+.0f}, i_m {im[R["b_freescale"]["ic"]]:.0f})')
    # draws distribution of chi2_min (b)
    cm = np.array([R['b']['chib'][d].min() for d in draws])
    log(f'(b) chi2_min over {len(draws)} orbit draws: median {np.median(cm):.1f}, 5-95% {np.percentile(cm, 5):.1f}-{np.percentile(cm, 95):.1f}, min {cm.min():.1f}')
    # free-period check
    for m in ('c', 'c2'):
        lo, hi = interval_P(R['Ps'], R[m]['scan'], R['scale2'])
        hit636 = lo - 2 * 1.73 <= 636.45 <= hi + 2 * 1.73; hit318 = lo - 1.73 <= 318.2 <= hi + 1.73
        # local minima near 636 / 318
        sc = R[m]['scan'] / R['scale2']
        near = {p0: float(sc[(R['Ps'] > p0 * 0.95) & (R['Ps'] < p0 * 1.05)].min() - sc.min()) for p0 in (636.45, 318.2)}
        log(f'free-period check ({m}): global min P {R[m]["P"]:.1f} d, interval {lo:.0f}-{hi:.0f} d; contains 636.45: {hit636}, 318.2: {hit318}; '
            f'Delta chi2_sc of best within +-5% of 636.45: {near[636.45]:.1f}, of 318.2: {near[318.2]:.1f}')
    # step 3: db/dt
    n = R['n']; tess = np.array([s == 'TESS' for s in R['src']])
    j = n[tess] - eps_nb[0]
    pred = {}
    for d in draws:
        B = NBD[d]['B'][:, j]; T = NBD[d]['T'][:, j]; y = yr(T)
        ym = y - y.mean(1, keepdims=True); pred[d] = (ym * (B - B.mean(1, keepdims=True))).sum(1) / (ym ** 2).sum(1)
    pr0 = pred[0]; prs = np.std(np.array([pred[d] for d in draws]), 0) if len(draws) > 2 else np.zeros_like(pr0)
    ob, obe = OBS[name]
    sig = np.sqrt(obe ** 2 + prs ** 2)
    dchi = (R['b']['chi_all'] - R['b']['chi2']) / R['scale2']
    okT = dchi <= 9; okB = np.abs(pr0 - ob) <= 3 * sig; allowed = okT & okB
    R['pred'] = pr0; R['prs'] = prs; R['dchi'] = dchi; R['allowed'] = allowed; R['obs_b'] = (ob, obe)
    def ranges(mask):
        s = []
        for b_ in (+1, -1):
            mm = mask & (br == b_)
            if mm.any(): s.append(f'branch {b_:+d}: phi {",".join(f"{a:.0f}" for a in phd[mm])} | i_m {im[mm].min():.0f}-{im[mm].max():.0f} deg')
        return '; '.join(s) if s else 'none'
    log(f'db/dt observed ({name} B-fit line) {ob:+.4f} +- {obe:.4f} /yr; predicted range over configs {pr0.min():+.4f} .. {pr0.max():+.4f} /yr; '
        f'at best TTV config {pr0[R["b"]["ib"]]:+.4f} +- {prs[R["b"]["ib"]]:.4f} (draw spread)')
    log(f'  configs with Delta chi2_sc(TTV) <= 9: {okT.sum()} / {len(okT)} ; with |db/dt| match (3 sigma): {okB.sum()} ; both: {allowed.sum()}')
    log(f'  TTV-allowed: {ranges(okT)}')
    log(f'  db/dt-allowed: {ranges(okB)}')
    log(f'  BOTH: {ranges(allowed)}')
    # per-draw: allowed region non-empty?
    ne = 0
    for d in draws:
        cd = R['b']['chib'][d]; dd = (cd - cd.min()) / R['scale2']
        ne += int(((dd <= 9) & (np.abs(pred[d] - ob) <= 3 * obe)).any())
    log(f'  draws with a non-empty joint region (own chi2 min, obs error only): {ne}/{len(draws)}')
    # verdict pieces
    bs = R['bic_sc']
    C1 = bs['d'] - bs['b'] >= 10; C2 = bs['b'] - min(bs['c'], bs['c2']) <= 10; C3 = bool(allowed.any())
    I1 = bs['b'] >= bs['d']; I3 = bs['b'] - min(bs['c'], bs['c2']) > 30
    VERD[name] = dict(C1=C1, C2=C2, C3=C3, I1=I1, I2=not C3, I3=I3, dBIC_db=bs['d'] - bs['b'], dBIC_bc=bs['b'] - min(bs['c'], bs['c2']))
    log(f'  rule pieces: C1 BIC(d)-BIC(b) = {bs["d"] - bs["b"]:+.1f} (>=10: {C1}); C2 BIC(b)-min(BIC c,c2) = {bs["b"] - min(bs["c"], bs["c2"]):+.1f} (<=10: {C2}); '
        f'C3 joint region non-empty: {C3}; inconsistent triggers: BIC(b)>=BIC(d) {I1}, empty region {not C3}, BIC(b)-min(c) > 30 {I3}')

V = VERD['T_P']
if V['I1'] or V['I2'] or V['I3']:
    verdict = 'inconsistent'
elif V['C1'] and V['C2'] and V['C3'] and all(VERD[s]['C1'] and VERD[s]['C2'] and VERD[s]['C3'] for s in ('T_O', 'T_P+G')):
    verdict = 'consistent'
else:
    verdict = 'not decisive'
log(f'\nVERDICT (prereg rule, primary T_P, checks T_O and T_P+G): {verdict}')
json.dump({'verdict': verdict, 'pieces': VERD}, open(f'{W}/out/s3_verdict{SUF}.json', 'w'), indent=1, default=lambda o: bool(o) if isinstance(o, np.bool_) else float(o))
open(f'{W}/out/s3_fit{SUF}.txt', 'w').write('\n'.join(out) + '\n')

# ---------------- figures
for name in ('T_P', 'T_P+G', 'T_O'):
    R = RES[name]; n, t, e = R['n'], R['t'], R['e']; X0 = np.c_[np.ones(len(n)), n - 30.]
    _, c = wlin(X0, t, e); oc = (t - X0 @ c) * 1440
    fig, axs = plt.subplots(2, 1, figsize=(10, 7.5), gridspec_kw=dict(height_ratios=[3, 1.4]))
    ax = axs[0]; g = np.array([s == 'ground' for s in R['src']])
    ax.errorbar(yr(t[~g]), oc[~g], e[~g] * 1440, fmt='o', ms=3, color='k', label='TESS per-transit')
    if g.any(): ax.errorbar(yr(t[g]), oc[g], e[g] * 1440, fmt='s', ms=4, color='tab:red', label='ground (ASTEP/MoanaES)')
    ne = np.arange(n.min() - 2, n.max() + 3); jj = ne - eps_nb[0]; tt = T0_L + ne * P_L
    for ic, col, lab in ((R['b']['ib'], 'tab:blue', f'three-body model, DR4 orbit, best orientation (mutual inclination {im[R["b"]["ib"]]:.0f} deg)'),):
        T = nom['T'][ic]; _, cb = wlin(X0, t - T[n - eps_nb[0]], e)
        mline = np.c_[np.ones(len(ne)), ne - 30.] @ cb
        ax.plot(yr(tt), (T[jj] + mline - np.c_[np.ones(len(ne)), ne - 30.] @ c) * 1440, '-', color=col, lw=1.2, label=lab)
    lt = nom['LT'][0]; _, ca = wlin(X0, t - lt[n - eps_nb[0]], e)
    ax.plot(yr(tt), (lt[jj] + np.c_[np.ones(len(ne)), ne - 30.] @ ca - np.c_[np.ones(len(ne)), ne - 30.] @ c) * 1440, '--', color='tab:green', lw=1, label='light-travel time only')
    for m, col in (('c', 'tab:orange'), ('c2', 'tab:purple')):
        ps = [R[m]['P']] if m == 'c' else [R[m]['P'], R[m]['P'] / 2]
        Xf = np.hstack([X0] + [np.c_[np.sin(2 * np.pi * t / p), np.cos(2 * np.pi * t / p)] for p in ps]); _, cf = wlin(Xf, t, e)
        Xg = np.hstack([np.c_[np.ones(len(ne)), ne - 30.]] + [np.c_[np.sin(2 * np.pi * tt / p), np.cos(2 * np.pi * tt / p)] for p in ps])
        ax.plot(yr(tt), (Xg @ cf - np.c_[np.ones(len(ne)), ne - 30.] @ c) * 1440, ':', color=col, lw=1.2, label=(f'one free sinusoid, P = {R[m]["P"]:.0f} d' if m == 'c' else f'two free sinusoids, P = {R[m]["P"]:.0f} d and P/2'))
    ax.set_ylabel('O - C (linear) [min]'); ax.legend(fontsize=7, loc='lower left'); ax.set_title('TOI-4505.01 transit times, ' + {'T_P': 'pulsations removed', 'T_P+G': 'pulsations removed, with ground transits', 'T_O': 'original light curves'}[name] + (' (error floor included)' if FLOOR else ''), fontsize=9)
    ax = axs[1]; s2 = R['scale2']
    ax.semilogx(R['Ps'], (R['c']['scan'] - R['c']['scan'].min()) / s2, color='tab:orange', lw=1, label='one sinusoid')
    ax.semilogx(R['Ps'], (R['c2']['scan'] - R['c2']['scan'].min()) / s2, color='tab:purple', lw=1, label='two sinusoids (P and P/2)')
    for p0 in (636.45, 318.2): ax.axvline(p0, color='tab:blue', lw=0.8, ls='--')
    ax.set_xlabel('trial period [d] (dashed: DR4 636.45 d and half)'); ax.set_ylabel('delta chi2 (scaled)'); ax.legend(fontsize=7); ax.set_ylim(0, None)
    fig.tight_layout(); fig.savefig(f'{W}/out/oc_models_{name.replace("+", "")}{SUF}.png', dpi=110); plt.close(fig)

R = RES['T_P']
fig, axs = plt.subplots(1, 2, figsize=(12, 4.8))
for ax, b_ in zip(axs, (+1, -1)):
    m = br == b_
    sc = ax.scatter(im[m], R['pred'][m], c=np.clip(R['dchi'][m], 0, 50), cmap='viridis_r', s=14, vmin=0, vmax=50)
    ax.errorbar(im[m], R['pred'][m], R['prs'][m], fmt='none', ecolor='0.7', lw=0.5, zorder=0)
    ob, obe = R['obs_b']; ax.axhspan(ob - 3 * obe, ob + 3 * obe, color='tab:red', alpha=0.15); ax.axhline(ob, color='tab:red', lw=1, label=f'observed db/dt {ob:+.4f} +- {obe:.4f} /yr (3 sigma band)')
    al = R['allowed'] & m; ax.plot(im[al], R['pred'][al], 'o', mfc='none', mec='r', ms=8, label='allowed by transit times and db/dt')
    ax.set_xlabel('mutual inclination i_m [deg]')
    if b_ > 0: ax.set_ylabel('predicted db/dt [1/yr] (three-body model, DR4 orbit)')
    ax.set_title(f'orientation branch {"+" if b_ > 0 else "-"}', fontsize=9); ax.legend(fontsize=7, loc='upper left')
plt.colorbar(sc, ax=axs, label='transit-time delta chi2 (scaled; pulsations removed)'); fig.savefig(f'{W}/out/dbdt_vs_im_map{SUF}.png', dpi=110); plt.close(fig)
