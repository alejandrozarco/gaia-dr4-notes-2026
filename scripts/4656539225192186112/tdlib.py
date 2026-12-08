"""tdlib.py -- per-sector transit-duration machinery for lane tdur.

Port of the old project's scripts/transit_duration (lib.py, v2_windows.py, v3_core.py, v6_persector.py), with
three changes: (1) batman is not installed, so the transit model is an own quadratic-limb-darkening model
(numerical integration of the occulted intensity over annuli, tabulated in z and interpolated), supersampled over
the exposure; (2) per-sector mid-time offsets come from a time-shift scan of the template (old 'sec' variant);
(3) generic for any host (other planets of the system masked from their ephemerides).
Note 8 update (2026-12-08): table NSUB of subsample numbers for the 200-s, 600-s and 1800-s full-frame cadences.
"""
import numpy as np
from scipy.optimize import minimize, minimize_scalar

# ---------------- transit model ----------------
_NR = 200
_s = (np.arange(_NR) + 0.5) / _NR
_cheb = 0.5 * (1 - np.cos(np.pi * _s))          # nodes clustered at both ends of [0, 1]
_wch = 0.5 * np.pi * np.sin(np.pi * _s) / _NR    # d(cheb)/ds * ds

def occult_table(k, u1, u2):
    """Relative flux deficit as a function of z (centre separation in stellar radii), quadratic limb darkening."""
    zg = np.unique(np.concatenate([np.linspace(0, max(0.0, 1 - 1.5 * k), 300), np.linspace(max(0.0, 1 - 1.5 * k), 1 + k + 1e-9, 500)]))
    nz = len(zg)
    F0 = np.pi * (1 - u1 / 3 - u2 / 6)
    out = np.zeros(nz)
    for j, z in enumerate(zg):
        lo, hi = max(0.0, z - k), min(1.0, z + k)
        if hi <= lo: continue
        r = lo + (hi - lo) * _cheb; w = (hi - lo) * _wch
        mu = np.sqrt(np.clip(1 - r * r, 0, None)); I = 1 - u1 * (1 - mu) - u2 * (1 - mu) ** 2
        if z > 0:
            c = (r * r + z * z - k * k) / (2 * r * z)
            a = np.arccos(np.clip(c, -1, 1))
        else:
            a = np.where(r < k, np.pi, 0.0)
        out[j] = np.sum(I * 2 * r * a * w) / F0
        if z < k:   # part of the star fully inside the planet disc (r < k - z) also covered by r-range above (a = pi there)
            pass
    return zg, out

class Template:
    def __init__(self, k, u1, u2):
        self.k, self.u1, self.u2 = k, u1, u2
        self.zg, self.dg = occult_table(k, u1, u2)
    def deficit(self, z):
        return np.interp(z, self.zg, self.dg, right=0.0)

def zfun(dt, P, aR, b):
    ph = 2 * np.pi * dt / P
    cosi = b / aR
    z = aR * np.sqrt(np.sin(ph) ** 2 + (cosi * np.cos(ph)) ** 2)
    return np.where(np.cos(ph) > 0, z, 99.)

# Fixed numbers of subsamples for the full-frame cadences (added 2026-12-08 for the 200-s, 600-s and 1800-s light curves of
# measure_ffi.py). 120 s is not in the table, so the 2-min fits (measure.py, data file 05) keep the 20-s rule (6 subsamples).
NSUB = {200: 4, 600: 10, 1800: 30}

class SS:
    """supersampling offsets for an exposure (NSUB for the full-frame cadences, else one subsample per 20 s)"""
    def __init__(self, exptime_s):
        key = int(round(exptime_s))
        n = NSUB[key] if key in NSUB else (max(1, int(round(exptime_s / 20.))) if exptime_s > 30 else 1)
        self.n = n; self.off = ((np.arange(n) + 0.5) / n - 0.5) * exptime_s / 86400.

def lc(dt, P, aR, b, tpl, ss):
    if b >= aR: return None
    d = 0.
    for o in ss.off: d = d + tpl.deficit(zfun(dt + o, P, aR, b))
    return 1 - d / ss.n

def t14(P, aR, b, k):
    si = np.sqrt(1 - (b / aR) ** 2)
    x = np.sqrt(np.clip((1 + k) ** 2 - b ** 2, 0, None)) / (aR * si)
    return P / np.pi * np.arcsin(np.clip(x, 0, 1))

def year(btjd):
    return 2000.0 + (np.asarray(btjd) + 2457000.0 - 2451544.5) / 365.25

def ld_q2u(q1, q2):
    s = np.sqrt(q1); return 2 * s * q2, s * (1 - 2 * q2)
def ld_u2q(u1, u2):
    return (u1 + u2) ** 2, u1 / (2 * (u1 + u2))

def ld_guess(teff):
    T = [3000, 3500, 5000, 6000, 7500, 10000, 15000]
    a = [0.20, 0.25, 0.42, 0.33, 0.25, 0.18, 0.12]; c = [0.38, 0.35, 0.20, 0.23, 0.27, 0.25, 0.22]
    if not np.isfinite(teff): teff = 5500.
    return float(np.interp(teff, T, a)), float(np.interp(teff, T, c))

# ---------------- windows ----------------
def windows(lcs, P, T0, D_d, others, half=None):
    """lcs: list of dict(sector, t, f, e, exptime, crowd, flfr). others: list of (P, T0, D_d) to mask."""
    half = max(0.2, 0.5 * D_d + 0.15) if half is None else half
    segs = []
    for L in lcs:
        t, f, e = L['t'], L['f'], L['e']
        oth = np.zeros(len(t), bool)
        for (Pq, Tq, Dq) in others:
            if not (np.isfinite(Pq) and np.isfinite(Tq) and Pq > 0): continue
            ph = (t - Tq + 0.5 * Pq) % Pq - 0.5 * Pq
            oth |= np.abs(ph) < (0.5 * (Dq if np.isfinite(Dq) else 0.1) + 0.025)
        n0, n1 = np.ceil((t.min() - T0) / P), np.floor((t.max() - T0) / P)
        cad = np.median(np.diff(t))
        for n in np.arange(n0, n1 + 1):
            tc = T0 + n * P
            sel = np.abs(t - tc) < half
            if sel.sum() < 10: continue
            tt, ff, ee, oo = t[sel], f[sel], e[sel], oth[sel]
            intr = np.abs(tt - tc) < 0.5 * D_d
            pre = (tt < tc - 0.5 * D_d - 0.01) & ~oo; post = (tt > tc + 0.5 * D_d + 0.01) & ~oo
            cov = (intr & ~oo).sum() / max(1, D_d / cad)
            if cov > 0.8 and pre.sum() * cad > 0.04 and post.sum() * cad > 0.04:
                k = ~oo
                segs.append(dict(sector=int(L['sector']), epoch=int(n), tc_lin=tc, t=tt[k], f=ff[k], e=ee[k], exptime=L['exptime']))
    return segs

# ---------------- data container with profiled quadratic baselines ----------------
class Data:
    def __init__(self, segs, P, nb=3):
        self.segs = segs; self.P = P; self.nb = nb
        self.tc = np.array([s['tc_lin'] for s in segs], float)
        self.mask = [np.ones(len(s['t']), bool) for s in segs]
        self.sig = np.array([np.std(np.diff(s['f'])) / np.sqrt(2) for s in segs])
        self.build()
    def build(self, idx=None):
        self.idx = list(range(len(self.segs))) if idx is None else list(idx)
        dt, f, w, st, X, ex = [], [], [], [], [], []
        n = 0
        for i in self.idx:
            s = self.segs[i]; m = self.mask[i]
            d = s['t'][m] - self.tc[i]
            st.append(n); n += m.sum()
            dt.append(d); f.append(s['f'][m]); w.append(np.full(m.sum(), 1 / self.sig[i] ** 2)); ex.append(np.full(m.sum(), s['exptime']))
            X.append(np.vstack([d ** j for j in range(self.nb)]).T)
        self.dt = np.concatenate(dt); self.f = np.concatenate(f); self.w = np.concatenate(w); self.ex = np.concatenate(ex)
        self.st = np.array(st); self.X = np.concatenate(X)
        self.groups = [(e, np.where(self.ex == e)[0], SS(e)) for e in np.unique(self.ex)]
    def model(self, aR, b, tpl, dt=None, stretch=1.0):
        dt = self.dt if dt is None else dt
        m = np.empty(len(dt))
        for e, ii, ss in self.groups:
            sse = SS(e / stretch) if stretch != 1.0 else ss
            r = lc(dt[ii] / stretch, self.P, aR, b, tpl, sse)
            if r is None: return None
            m[ii] = r
        return m
    def profile(self, m):
        A = m[:, None] * self.X; Aw = A * self.w[:, None]
        M = np.einsum('ni,nj->nij', Aw, A); V = Aw * self.f[:, None]
        Ms = np.add.reduceat(M, self.st, axis=0); Vs = np.add.reduceat(V, self.st, axis=0)
        c = np.linalg.solve(Ms, Vs[..., None])[..., 0]
        seglen = np.diff(np.append(self.st, len(self.f)))
        return np.sum(A * np.repeat(c, seglen, axis=0), axis=1)
    def chi2_m(self, m):
        if m is None: return 1e30
        r = self.f - self.profile(m); return float(np.sum(r * r * self.w))
    def chi2(self, k, aR, b, tpl):
        return self.chi2_m(self.model(aR, b, tpl))

def clip(D, aR, b, tpl, up=4.0, dn=6.0):
    m = D.model(aR, b, tpl); r = D.f - D.profile(m); n = 0
    for j, i in enumerate(D.idx):
        a = D.st[j]; e = D.st[j + 1] if j + 1 < len(D.st) else len(D.f)
        rr = r[a:e]; s = 1.4826 * np.median(np.abs(rr - np.median(rr)))
        if s <= 0: continue
        D.sig[i] = s
        bad = (rr > up * s) | (rr < -dn * s); bad = bad | np.roll(bad, 1) | np.roll(bad, -1)
        ii = np.where(D.mask[i])[0]; D.mask[i][ii[bad]] = False; n += bad.sum()
    D.build(D.idx); return n

def sector_offsets(D, aR, b, tpl, half_min=30., step_min=0.5):
    """per-sector shift of all transit centres (template scan); returns dict sector -> (shift_d, err_d, ok)"""
    sec = np.array([s['sector'] for s in D.segs]); res = {}
    base_tc = np.array([s['tc_lin'] for s in D.segs])
    for ss in np.unique(sec):
        idx = np.where(sec == ss)[0]
        Ds = Data([D.segs[i] for i in idx], D.P, D.nb); Ds.mask = [D.mask[i] for i in idx]; Ds.sig = D.sig[idx].copy()
        sh = np.arange(-half_min, half_min + 1e-9, step_min) / 1440.
        ch = []
        for x in sh:
            Ds.tc = base_tc[idx] + x; Ds.build(); ch.append(Ds.chi2(tpl.k, aR, b, tpl))
        ch = np.array(ch); j = int(np.argmin(ch))
        if 2 <= j <= len(ch) - 3:
            a = np.polyfit(sh[j - 2:j + 3], ch[j - 2:j + 3], 2); best = -a[1] / (2 * a[0]); err = 1 / np.sqrt(a[0]) if a[0] > 0 else np.nan
            res[int(ss)] = (best, err, True)
        else:
            res[int(ss)] = (sh[j], np.nan, False)
    return res

def fit_common(D, k0, aR0, b0, u0, su=0.1, quick=False):
    q10, q20 = ld_u2q(*u0)
    def fun(th):
        k, laR, b, q1, q2 = th; aR = np.exp(laR)
        if not (0 < q1 < 1 and 0 < q2 < 1 and 0.003 < k < 0.5 and 1.5 < aR < 400 and 0 <= b < 1 + k and b < aR): return 1e30
        u1, u2 = ld_q2u(q1, q2)
        tpl = Template(k, u1, u2)
        return D.chi2(k, aR, b, tpl) + ((u1 - u0[0]) / su) ** 2 + ((u2 - u0[1]) / su) ** 2
    best = None
    for bs in ([b0] if quick else sorted(set([b0, 0.3, 0.7]))):
        x0 = [k0, np.log(aR0), min(bs, 0.95), q10, q20]
        r = minimize(fun, x0, method='Nelder-Mead', options=dict(maxiter=1500, maxfev=1500, xatol=1e-5, fatol=1e-3))
        if best is None or r.fun < best.fun: best = r
    r = minimize(fun, best.x, method='Nelder-Mead', options=dict(maxiter=2000, maxfev=2000, xatol=1e-6, fatol=1e-4))
    k, laR, b, q1, q2 = r.x; u1, u2 = ld_q2u(q1, q2)
    return dict(k=float(k), aR=float(np.exp(laR)), b=float(b), u1=float(u1), u2=float(u2), chi2=float(r.fun), n=len(D.f))

def per_sector(D, P, k, aR, b0, u1, u2, nb_grid=241, do_w=True):
    tpl = Template(k, u1, u2)
    sec = np.array([s['sector'] for s in D.segs]); out = []
    bmax = min(1 + k, aR - 1e-6) - 1e-4
    bg = np.linspace(0, bmax, nb_grid)
    Tg = t14(P, aR, bg, k) * 1440
    for ss in np.unique(sec):
        idx = np.where(sec == ss)[0]
        Ds = Data([D.segs[i] for i in idx], P, D.nb); Ds.mask = [D.mask[i] for i in idx]; Ds.sig = D.sig[idx].copy(); Ds.tc = D.tc[idx].copy(); Ds.build()
        ch0 = np.array([Ds.chi2(k, aR, bb, tpl) for bb in bg]); j0 = int(np.argmin(ch0))
        bf = np.linspace(bg[max(0, j0 - 4)], bg[min(len(bg) - 1, j0 + 4)], 81)
        cf = np.array([Ds.chi2(k, aR, bb, tpl) for bb in bf])
        bgs = np.concatenate([bg, bf]); ch = np.concatenate([ch0, cf]); o = np.argsort(bgs); bgs, ch = bgs[o], ch[o]
        j = int(np.argmin(ch)); Tgs = t14(P, aR, bgs, k) * 1440
        edge = bool(abs(bgs[j] - bg[0]) < 1e-12 or abs(bgs[j] - bg[-1]) < 1e-12)
        chi_flat = Ds.chi2_m(np.ones(len(Ds.f)))
        dof = len(Ds.f) - 3 * len(idx) - 1
        s2 = max(1.0, ch[j] / dof)
        ins = (ch - ch[j]) / s2 <= 1
        Tin = Tgs[ins]
        row = dict(sector=int(ss), year=float(np.mean(year(Ds.tc))), ntr=int(len(idx)), npts=int(len(Ds.f)),
                   b=float(bgs[j]), b_lo=float(bgs[ins].min()), b_hi=float(bgs[ins].max()), T14=float(Tgs[j]), T14_lo=float(Tin.min()), T14_hi=float(Tin.max()),
                   dchi2_transit=float(chi_flat - ch[j]), chi2red=float(ch[j] / dof), edge_b=edge, edge_lo=bool(edge and bgs[j] < 0.5), edge_hi=bool(edge and bgs[j] > 0.5))
        if do_w:
            def chi_w(w):
                dep = 1 - Ds.model(aR, b0, tpl, stretch=w)
                r = minimize_scalar(lambda A: Ds.chi2_m(1 - A * dep), bounds=(0.2, 2.5), method='bounded', options=dict(xatol=1e-3))
                return r.fun, r.x
            wg = np.linspace(0.6, 1.5, 31)
            cw = np.array([chi_w(w)[0] for w in wg]); jw = int(np.argmin(cw))
            # refine
            wf = np.linspace(wg[max(0, jw - 1)], wg[min(len(wg) - 1, jw + 1)], 13)
            cf = np.array([chi_w(w)[0] for w in wf]); jf = int(np.argmin(cf))
            wall = np.concatenate([wg, wf]); call = np.concatenate([cw, cf])
            win = wall[(call - cf[jf]) / s2 <= 1]
            row.update(w=float(wf[jf]), w_lo=float(win.min()), w_hi=float(win.max()), A=float(chi_w(wf[jf])[1]), edge_w=bool(jw in (0, len(wg) - 1)))
        out.append(row)
    return out

def reg(x, y, e, ref=2022.0):
    x = np.asarray(x, float); y = np.asarray(y, float); e = np.asarray(e, float)
    if len(x) < 3 or np.ptp(x) <= 0: return None
    A = np.vstack([np.ones_like(x), x - ref]).T; W = 1 / e ** 2
    cov = np.linalg.inv(A.T @ (A * W[:, None])); c = cov @ (A.T @ (W * y)); r = y - A @ c
    chi = float(np.sum(r * r * W)); dof = len(y) - 2; sc = np.sqrt(max(1, chi / dof)) if dof > 0 else 1.0
    chic = float(np.sum((y - np.sum(W * y) / np.sum(W)) ** 2 * W))
    err = float(np.sqrt(cov[1, 1]) * sc)
    return dict(slope=float(c[1]), err=err, z=float(c[1] / err), err_formal=float(np.sqrt(cov[1, 1])), chi2_lin=chi, chi2_const=chic, dof=dof, n=len(x), span=float(np.ptp(x)), icpt=float(c[0]))
