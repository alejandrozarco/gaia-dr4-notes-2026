"""Step 1 (prereg out/prereg.txt): per-sector b (B-fit) and per-transit mid-times (T-fit, fixed shape) for TOI-4505.01 from the cached TESS
light curves (pre-whitened P = primary, original O = check), plus ExoFOP ground transits with fixed shape.
INJECTION VARIANT (prereg_addendum_1): usage: s1_inject.py WORK P DPHI -- injects a strictly periodic constant-b transit at
T0 + DPHI*P into the light curves and runs the unchanged pipeline with T0 -> T0 + DPHI*P (no ground).
Model functions from dtchain.py in this folder (unchanged copy of the duration search's chain)."""
import os
for v in ['OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS']: os.environ[v] = '1'
import sys, glob, json
import numpy as np
W, VER = sys.argv[1], sys.argv[2]
DPHI = float(sys.argv[3]); B_INJ = 0.6754
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import dtchain as C

RJ = json.load(open(f'{W}/data/F00283.json'))
R = RJ['real']; tp = R['template']; P = R['P']; T0 = R['T0']; Dd = RJ['spec']['Dh'] / 24.
k, aR, u1, u2 = tp['k'], tp['aR'], tp['u1'], tp['u2']
TPL = C.Template(k, u1, u2)
T0_REAL = T0; T0 = T0 + DPHI * P
HALF = 0.5 * C.t14(P, aR, 0.65, k) + 0.21
GROUND_RAW = os.environ.get('GROUND_RAW', os.path.join(W, 'raw', 'exofop_4505'))   # ASTEP files from ExoFOP
out = []


def log(s):
    print(s, flush=True); out.append(s)


def load_lcs(ver):
    d = f'{W}/data/lc_pw' if ver == 'P' else f'{W}/data/lc'
    L = []
    for f in sorted(glob.glob(f'{d}/150299840_s*.npz')):
        z = np.load(f, allow_pickle=False); m = json.loads(str(z['meta']))
        t = z['t']; y = z['pdc']; ok = np.isfinite(t) & np.isfinite(y)
        L.append(dict(sector=m['sector'], prov=m['prov'], t=t[ok], pdc=y[ok], sap=z['sap'][ok], exptime=float(m['exptime']), crowd=m.get('crowd')))
    return L


def quadfit(dt, y, w):
    X = np.vstack([np.ones_like(dt), dt, dt * dt]).T
    c, *_ = np.linalg.lstsq(X * np.sqrt(w)[:, None], y * np.sqrt(w), rcond=None)
    return X @ c


def chi2_tc(seg, m, tc, b, A, sig, freeA=False):
    """chi2 of one transit window at mid-time tc, quadratic baseline profiled (and A if freeA)."""
    t = seg['t'][m]; f = seg['pdc'][m]; dt = t - tc
    d = C.deficit(dt, np.full(len(t), seg['exptime']), P, aR, b, TPL)
    X = np.vstack([np.ones_like(dt), dt, dt * dt] + ([-d] if freeA else [])).T
    y = f if freeA else f + A * d
    sg = sig[m] if np.ndim(sig) else sig
    w = np.broadcast_to(1 / np.asarray(sg, float) ** 2, len(t))
    c, *_ = np.linalg.lstsq(X * np.sqrt(w)[:, None], y * np.sqrt(w), rcond=None)
    r = (y - X @ c)
    mod = X @ c - (0 if freeA else A * d)
    return float(np.sum(r * r * w)), mod, (c[-1] if freeA else A)


def fit_tc(seg, m, tc0, b, A, sig, freeA=False, span=150., step=0.5, fine=True):
    g = tc0 + np.arange(-span, span + 1e-9, step) / 1440.
    cs = np.array([chi2_tc(seg, m, x, b, A, sig, freeA)[0] for x in g])
    i = int(np.argmin(cs))
    if fine:
        g2 = g[i] + np.arange(-2 * step, 2 * step + 1e-9, step / 10) / 1440.
        c2 = np.array([chi2_tc(seg, m, x, b, A, sig, freeA)[0] for x in g2])
        j = int(np.argmin(c2))
        if 0 < j < len(g2) - 1:
            a_, b_, c_ = c2[j - 1], c2[j], c2[j + 1]; h = g2[1] - g2[0]
            den = a_ - 2 * b_ + c_
            x = g2[j] + (0.5 * h * (a_ - c_) / den if den > 0 else 0.)
            curv = den / h ** 2 if den > 0 else np.nan
        else:
            x = g2[j]; curv = np.nan
        edge = i in (0, len(g) - 1)
        return x, (np.sqrt(2 / curv) if curv > 0 else np.nan), edge, g, cs
    return g[i], np.nan, i in (0, len(g) - 1), g, cs


def beta_factor(res, t):
    cad = np.median(np.diff(t)) * 1440; bs = []
    for mm in (10, 20, 30, 45, 60):
        nb = int(round(mm / cad))
        if nb < 2: continue
        nbin = len(res) // nb
        if nbin < 5: continue
        rb = res[:nbin * nb].reshape(nbin, nb).mean(1); s1 = res.std()
        bs.append(rb.std() / (s1 / np.sqrt(nb) * np.sqrt(nbin / (nbin - 1))))
    return max(1.0, float(np.median(bs))) if bs else 1.0


def robust_sig(r):
    s = 1.4826 * np.median(np.abs(r - np.median(r)))
    return s if s > 0 else np.std(r)


# ------------------------------------------------------------------ TESS
lcs = load_lcs(VER)
for L_ in lcs:
    n_ = np.round((L_['t'] - T0) / P); dtt = L_['t'] - (T0 + n_ * P)
    dinj = C.deficit(dtt, np.full(len(dtt), L_['exptime']), P, aR, B_INJ, TPL)
    med = np.median(L_['pdc']); L_['pdc'] = L_['pdc'] - dinj * med; L_['sap'] = L_['sap'] - dinj * np.median(L_['sap'])
segs = C.windows(lcs, P, T0, Dd, [], half=HALF)
log(f's1_inject DPHI={DPHI} b_inj={B_INJ} VER={VER}: {len(lcs)} sectors, {len(segs)} full-coverage windows (half-window {HALF:.3f} d); P {P:.7f} T0 {T0:.5f}; '
    f'k {k:.5f} a/R* {aR:.3f} u {u1:.3f},{u2:.3f}')
secs = sorted(set(s['sector'] for s in segs))
tcs = {id(s): s['tc_lin'] for s in segs}
sig = {}
bgrid = np.arange(0.30, 0.9001, 0.005)
SEC = {}
for sec in secs:
    S = [s for s in segs if s['sector'] == sec]
    # initial: per transit, b 0.65, A free
    for s in S:
        m = s['mask_pdc']; sg = np.std(np.diff(s['pdc'][m])) / np.sqrt(2)
        x, *_ = fit_tc(s, m, s['tc_lin'], 0.65, 1.0, sg, freeA=True, fine=False)
        _, mod, _ = chi2_tc(s, m, x, 0.65, 1.0, sg, True)
        r = s['pdc'][m] - mod; sd = robust_sig(r)
        bad = (r > 4 * sd) | (r < -6 * sd); bad = bad | np.roll(bad, 1) | np.roll(bad, -1)
        ii = np.where(m)[0]; s['mask_pdc'][ii[bad]] = False
        tcs[id(s)] = x; sig[id(s)] = sd
    b_s, A_s = 0.65, 1.0
    for it in range(2):
        tl = [tcs[id(s)] for s in S]
        F = C.Fast(S, tl, 'pdc', [sig[id(s)] for s in S])
        cs = []; As = []
        for b in bgrid:
            d = C.model_d(F, P, aR, b, TPL); _, cf, A = F.chi2(d); cs.append(cf); As.append(A)
        cs = np.array(cs); i = int(np.argmin(cs))
        if 0 < i < len(bgrid) - 1:
            a_, b_, c_ = cs[i - 1:i + 2]; den = a_ - 2 * b_ + c_
            b_s = bgrid[i] + (0.5 * 0.005 * (a_ - c_) / den if den > 0 else 0)
        else:
            b_s = bgrid[i]
        A_s = As[i]
        for s in S:
            m = s['mask_pdc']
            x, *_ = fit_tc(s, m, tcs[id(s)], b_s, A_s, sig[id(s)], span=60., step=0.5, fine=True)[:3]
            tcs[id(s)] = x
    # final profile for error
    tl = [tcs[id(s)] for s in S]
    F = C.Fast(S, tl, 'pdc', [sig[id(s)] for s in S])
    cs = np.array([F.chi2(C.model_d(F, P, aR, b, TPL))[1] for b in bgrid]); i0 = int(np.argmin(cs))
    npar = 3 * len(S) + 2 + len(S)
    chinu = cs[i0] / max(1, F.n - npar)
    res_all = []; bets = []
    d = C.model_d(F, P, aR, b_s, TPL); _, _, A_s = F.chi2(d)
    rs = F.resid_sig(d, A_s)
    for s, rr in zip(S, rs):
        bets.append(beta_factor(rr, s['t'][s['mask_pdc']]))
    bet = float(np.median(bets))
    dd = (cs - cs.min()) / max(chinu, 1.0) / bet ** 2
    def cross(rng):
        for j in rng:
            if dd[j] > 1.0:
                jj = j - 1 if rng.step > 0 else j + 1
                return bgrid[jj] + (bgrid[j] - bgrid[jj]) * (1.0 - dd[jj]) / (dd[j] - dd[jj])
        return np.nan
    bhi = cross(range(i0 + 1, len(bgrid), 1)); blo = cross(range(i0 - 1, -1, -1))
    berr = 0.5 * (bhi - blo) if np.isfinite(bhi) and np.isfinite(blo) else np.nan
    yr = float(np.mean([C.year(x) for x in tl]))
    SEC[sec] = dict(sector=sec, year=yr, exptime=S[0]['exptime'], ntr=len(S), b=float(b_s), b_err=float(berr), A=float(A_s),
                    chinu=float(chinu), beta=bet, T14=float(C.t14(P, aR, b_s, k) * 1440), edge=bool(i0 in (0, len(bgrid) - 1)))
    log(f'  B sector {sec:3d} {yr:.3f} exp {S[0]["exptime"]:.0f} ntr {len(S)} b {b_s:.4f} +- {berr:.4f} A {A_s:.3f} chi2nu {chinu:.2f} beta {bet:.2f} T14 {SEC[sec]["T14"]:.1f}')

# b line
yy = np.array([SEC[s]['year'] for s in secs]); bb = np.array([SEC[s]['b'] for s in secs]); be = np.array([SEC[s]['b_err'] for s in secs])
ex = np.array([SEC[s]['exptime'] for s in secs])
good = np.isfinite(be) & (be > 0)


def wline(m):
    X = np.c_[np.ones(m.sum()), yy[m] - 2022]; w = 1 / be[m] ** 2
    Cv = np.linalg.inv(X.T @ (X * w[:, None])); p = Cv @ (X.T @ (w * bb[m]))
    c2 = float((((bb[m] - X @ p) / be[m]) ** 2).sum()); nu = m.sum() - 2; s = max(1.0, c2 / nu)
    return p, Cv * s, c2, nu


pl, Cl, c2l, nul = wline(good)
p12, C12, c212, nu12 = wline(good & (ex <= 200))
log(f'b line (all sectors, n={good.sum()}): b = {pl[0]:.4f} + ({pl[1]:+.5f} +- {np.sqrt(Cl[1,1]):.5f})*(yr-2022); chi2 {c2l:.1f}/{nul} '
    f'(errors scaled by sqrt(chi2nu) if > 1)')
log(f'b line (120/200-s only, n={(good & (ex <= 200)).sum()}): b = {p12[0]:.4f} + ({p12[1]:+.5f} +- {np.sqrt(C12[1,1]):.5f})*(yr-2022); chi2 {c212:.1f}/{nu12}')
blin = lambda y: pl[0] + pl[1] * (y - 2022)

# ------------------------------------------------------------------ T-fit per transit (fixed shape)
rng = np.random.default_rng(4505)
TT = []
for s in segs:
    sec = s['sector']; m = s['mask_pdc']; t = s['t'][m]
    b_t = float(blin(C.year(tcs[id(s)]))); A_t = SEC[sec]['A']
    x, ef, edge, g, cs = fit_tc(s, m, tcs[id(s)], b_t, A_t, sig[id(s)], span=150., step=0.5)
    c2m, mod, _ = chi2_tc(s, m, x, b_t, A_t, sig[id(s)])
    r = s['pdc'][m] - mod; n = len(r); chinu = c2m / max(1, n - 4)
    bet = beta_factor(r, t)
    e_form = ef * np.sqrt(max(chinu, 1.0))
    e_beta = e_form * bet
    # prayer bead: cyclic shifts of residuals
    nsh = max(60, 0); shifts = np.unique(np.linspace(1, n - 1, nsh).astype(int))
    pb = []
    for sh in shifts:
        y2 = mod + np.roll(r, sh)
        s2 = dict(s); s2['pdc'] = s['pdc'].copy(); s2['pdc'][m] = y2
        xx, *_ = fit_tc(s2, m, x, b_t, A_t, sig[id(s)], span=40., step=0.5, fine=True)[:3]
        pb.append(xx)
    e_pb = float(np.std(pb)) if len(pb) > 5 else np.nan
    err = np.nanmax([e_beta, e_pb])
    ep = int(round((x - T0) / P))
    TT.append(dict(src='TESS', sector=sec, exptime=s['exptime'], epoch=ep, tc=float(x), err=float(err), e_form=float(e_form),
                   e_beta=float(e_beta), e_pb=e_pb, beta=bet, chinu=float(chinu), b_used=b_t, A_used=A_t, edge=bool(edge), n=int(n)))
    log(f'  T S{sec:3d} E{ep:4d} tc {x:.5f} O-C(lane) {(x - (T0 + ep * P)) * 1440:+7.2f} min  err {err * 1440:5.2f} (form {e_form * 1440:.2f} '
        f'beta {bet:.2f} pb {e_pb * 1440:.2f}) chi2nu {chinu:.2f}{" EDGE" if edge else ""}')

# ------------------------------------------------------------------ ground (fixed shape, A = 1)
GF = [('236285', 'ASTEP 0.4m', 'Rc', '2021-08-11', 'csv', 'full'), ('891289', 'ASTEP+ 0.4m', 'R', '2022-07-08', 'csv', 'full'),
      ('890519', 'ASTEP+ 0.4m', 'R', '2022-08-16', 'csv', 'full'), ('211970', 'ASTEP 0.4m', 'Rc', '2021-05-06', 'csv', 'partial'),
      ('927302', 'ASTEP+ 0.4m', 'R', '2023-04-26', 'csv', 'partial'), ('927297', 'ASTEP+ 0.4m', 'B', '2023-04-26', 'csv', 'partial'),
      ('927398', 'ASTEP+ 0.4m', 'R', '2023-06-24', 'csv', 'partial'), ('927391', 'ASTEP+ 0.4m', 'B', '2023-06-24', 'csv', 'partial'),
      ('935233', 'MoanaES 0.6m', 'r', '2022-02-02', 'dat', 'partial'), ('935329', 'MoanaES 0.6m', 'r', '2022-03-13', 'dat', 'partial'),
      ('935425', 'MoanaES 0.6m', 'r', '2022-04-21', 'dat', 'partial'), ('935680', 'MoanaES 0.6m', 'i', '2022-11-21', 'dat', 'partial'),
      ('935767', 'MoanaES 0.6m', 'r', '2022-12-30', 'dat', 'partial')]


def gload(fid, kind):
    rows = []
    for line in open(f'{GROUND_RAW}/f_{fid}.bin', errors='replace'):
        s_ = line.strip().replace(',', ' ').split()
        if not s_ or s_[0].startswith('#') or s_[0].upper().startswith('BJD'): continue
        try: rows.append([float(x) for x in s_])
        except ValueError: continue
    a = np.array(rows)
    if kind == 'csv':
        t = a[:, 0] + (2460000 if np.median(a[:, 0]) < 1000 else 2450000) - 2457000; f = a[:, 1]; e = a[:, 2]
    else:
        t = a[:, 0] - 2457000; f = 10 ** (-0.4 * (a[:, 1] - np.median(a[:, 1]))); e = a[:, 2] * 0.921 * f
    o = np.argsort(t); g = np.isfinite(f) & np.isfinite(e) & (e > 0); o = o[g[o]]
    return t[o], f[o], e[o]


GR = []
if False:
    for fid, tel, flt, date, kind, cov in GF:
        t, f, e = gload(fid, kind)
        if len(t) < 30: log(f'  G {date} {tel} {flt}: too few points'); continue
        f = f / np.median(f)
        tex = max(np.median(np.diff(t)) * 86400, 1.0)
        seg = dict(t=t, pdc=f, exptime=tex)
        m = np.ones(len(t), bool)
        ep = int(round((t.mean() - T0) / P)); tcl = T0 + ep * P
        b_t = float(blin(C.year(tcl)))
        res_ = {}
        for lab, freeA in (('A1', False), ('Afree', True)):
            x, ef, edge, g, cs = fit_tc(seg, m, tcl, b_t, 1.0, e, freeA=freeA, span=200., step=1.0)
            c2m, mod, Ah = chi2_tc(seg, m, x, b_t, 1.0, e, freeA)
            r = f - mod; keep = np.abs(r - np.median(r)) < 5 * np.std(r)
            if (~keep).sum():
                seg2 = dict(t=t[keep], pdc=f[keep], exptime=tex); m2 = np.ones(keep.sum(), bool)
                x, ef, edge, g, cs = fit_tc(seg2, m2, tcl, b_t, 1.0, e[keep], freeA=freeA, span=200., step=1.0)
                c2m, mod, Ah = chi2_tc(seg2, m2, x, b_t, 1.0, e[keep], freeA); tt = t[keep]; r = f[keep] - mod; ee = e[keep]
            else:
                tt = t; ee = e
            chinu = c2m / max(1, len(tt) - 5); bet = beta_factor(r, tt)
            err = ef * np.sqrt(max(chinu, 1.0)) * bet
            h = C.t14(P, aR, b_t, k) / 2; t1, t4 = x - h, x + h
            in1 = tt.min() < t1 < tt.max(); in4 = tt.min() < t4 < tt.max()
            res_[lab] = dict(tc=float(x), err=float(err), chinu=float(chinu), beta=float(bet), A=float(Ah), T1_in=bool(in1), T4_in=bool(in4), edge=bool(edge))
        a1 = res_['A1']
        use = (cov == 'full' and a1['T1_in'] and a1['T4_in']) or (cov == 'partial' and (a1['T1_in'] or a1['T4_in']) and a1['err'] * 1440 < 30 and not a1['edge'])
        GR.append(dict(src='ground', fid=fid, tel=tel, flt=flt, date=date, cov=cov, epoch=ep, use=bool(use), **{f'{kk}_{lab}': vv for lab in res_ for kk, vv in res_[lab].items()}))
        log(f'  G {date} {tel:12s} {flt:2s} {cov:7s} E{ep:4d} tc(A=1) {a1["tc"]:.5f} O-C(lane) {(a1["tc"] - tcl) * 1440:+7.1f} +- {a1["err"] * 1440:5.1f} min '
            f'chi2nu {a1["chinu"]:.2f} beta {a1["beta"]:.2f} T1in {a1["T1_in"]} T4in {a1["T4_in"]} | Afree: {(res_["Afree"]["tc"] - tcl) * 1440:+7.1f} +- '
            f'{res_["Afree"]["err"] * 1440:5.1f} A {res_["Afree"]["A"]:.2f} | USE {use}')

json.dump(dict(VER=VER, sectors=SEC, bline=dict(p=pl.tolist(), C=Cl.tolist(), chi2=c2l, nu=nul), bline120=dict(p=p12.tolist(), C=C12.tolist(), chi2=c212, nu=nu12),
               tess=TT, ground=GR), open(f'{W}/out/inject/s1_inj_{DPHI:.2f}.json', 'w'), indent=1, default=float)
open(f'{W}/out/inject/s1_inj_{DPHI:.2f}.txt', 'w').write('\n'.join(out) + '\n')
