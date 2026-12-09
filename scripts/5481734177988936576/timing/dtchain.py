"""dtchain.py -- per-sector transit-duration chain of the duration search. Patched copy of tdlib.py (note 8,
scripts/4656539225192186112/ in this repository; own quadratic-LD model, numpy/scipy only). Patches (section 2 of the search's
rule file, which is not included here):
 P2 dilution-free b fit: additive model f = poly_i(t) - A d(t), per-transit quadratic baseline profiled analytically, A free (one per
    sector) -> 'freeA'; A = 1 -> 'fixA' (regression). P4 full-phase box scan of the ephemeris. P7 exposure integration with
    ceil(texp/20 s) midpoint sub-exposures per point group. P8 positive-flux guard. P11 'sec' and 'ptt' timing variants.
 P12 constant-b copies and b(t) ramps injected into the raw fluxes before windows. Copied functions keep their tdur names.
v4 (the search's rule addendum 4): X1 parabolic chi2(b) minimum + interpolated Delta-chi2 crossings + grid floor; depth-scale A errors and A at the
 template b (X2 depth statistic); X3 wide P scan (+-0.5 %); depth-fade option in inject (fresh held-out injections)."""
import numpy as np
from scipy.optimize import minimize

# ---------------- transit model (tdlib copy) ----------------
_NR = 200
_s = (np.arange(_NR) + 0.5) / _NR
_cheb = 0.5 * (1 - np.cos(np.pi * _s))
_wch = 0.5 * np.pi * np.sin(np.pi * _s) / _NR
_sc = (np.arange(100) + 0.5) / 100
_cheb_c = 0.5 * (1 - np.cos(np.pi * _sc))
_wch_c = 0.5 * np.pi * np.sin(np.pi * _sc) / 100


def occult_table_loop(k, u1, u2):
    """original tdlib loop (kept for the equality test)"""
    zg = np.unique(np.concatenate([np.linspace(0, max(0.0, 1 - 1.5 * k), 300), np.linspace(max(0.0, 1 - 1.5 * k), 1 + k + 1e-9, 500)]))
    F0 = np.pi * (1 - u1 / 3 - u2 / 6)
    out = np.zeros(len(zg))
    for j, z in enumerate(zg):
        lo, hi = max(0.0, z - k), min(1.0, z + k)
        if hi <= lo: continue
        r = lo + (hi - lo) * _cheb; w = (hi - lo) * _wch
        mu = np.sqrt(np.clip(1 - r * r, 0, None)); I = 1 - u1 * (1 - mu) - u2 * (1 - mu) ** 2
        if z > 0:
            a = np.arccos(np.clip((r * r + z * z - k * k) / (2 * r * z), -1, 1))
        else:
            a = np.where(r < k, np.pi, 0.0)
        out[j] = np.sum(I * 2 * r * a * w) / F0
    return zg, out


def occult_table(k, u1, u2, coarse=False, dense=False):
    """vectorised version of the tdlib loop (same nodes, same sums); coarse=True (template search only): 150+250 z nodes, 100 r nodes."""
    n1, n2 = (150, 250) if coarse else ((900, 1500) if dense else (300, 500))   # v4: dense table for injections only
    zg = np.unique(np.concatenate([np.linspace(0, max(0.0, 1 - 1.5 * k), n1), np.linspace(max(0.0, 1 - 1.5 * k), 1 + k + 1e-9, n2)]))
    ch, wc = (_cheb_c, _wch_c) if coarse else (_cheb, _wch)
    F0 = np.pi * (1 - u1 / 3 - u2 / 6)
    lo = np.maximum(0.0, zg - k); hi = np.minimum(1.0, zg + k); ok = hi > lo
    r = lo[:, None] + (hi - lo)[:, None] * ch[None, :]; w = (hi - lo)[:, None] * wc[None, :]
    mu = np.sqrt(np.clip(1 - r * r, 0, None)); I = 1 - u1 * (1 - mu) - u2 * (1 - mu) ** 2
    zz = zg[:, None]
    with np.errstate(divide='ignore', invalid='ignore'):
        c = (r * r + zz * zz - k * k) / (2 * r * zz)
    a = np.where(zz > 0, np.arccos(np.clip(np.nan_to_num(c, nan=1.0), -1, 1)), np.where(r < k, np.pi, 0.0))
    out = np.where(ok, np.sum(I * 2 * r * a * w, axis=1) / F0, 0.0)
    return zg, out


class Template:
    def __init__(self, k, u1, u2, coarse=False, dense=False):
        self.k, self.u1, self.u2 = k, u1, u2
        self.zg, self.dg = occult_table(k, u1, u2, coarse, dense)

    def deficit(self, z):
        return np.interp(z, self.zg, self.dg, right=0.0)


def nsub(texp):
    return max(1, int(np.ceil(texp / 20.0 - 1e-6)))     # P7: 20 s -> 1, 120 -> 6, 200 -> 10, 600 -> 30, 1800 -> 90


def sub_offsets(texp):
    n = nsub(texp)
    return ((np.arange(n) + 0.5) / n - 0.5) * texp / 86400.


def zfun(dt, P, aR, b):
    ph = 2 * np.pi * dt / P
    cosi = b / aR
    z = aR * np.sqrt(np.sin(ph) ** 2 + (cosi * np.cos(ph)) ** 2)
    return np.where(np.cos(ph) > 0, z, 99.)


def _half_max(P, aR, k):
    x = (1 + k) / aR
    return P / 4. if x >= 1 else P / np.pi * np.arcsin(x) / 2.


def deficit(dt, texp_arr, P, aR, b, tpl, stretch=1.0, cache=None):
    """exposure-integrated flux deficit (1 - model); b may be an array (ramps) of the same length as dt.
    Only points with |dt| < T14(b=0)/2 * stretch + texp/2 are evaluated (the deficit is exactly 0 elsewhere for b >= 0)."""
    d = np.zeros(len(dt)); hm = _half_max(P, aR, tpl.k)
    for e in np.unique(texp_arr):
        lim = hm * stretch + 0.5 * e / 86400. + 1e-5
        if cache is not None and stretch == 1.0 and not np.ndim(b) and e in cache:
            ii, adt, trig = cache[e]
            n = int(np.searchsorted(adt, lim))
            if n == 0: continue
            acc = 0.
            for S2, C2, pos in trig:
                z = np.where(pos[:n], np.sqrt(aR * aR * S2[:n] + b * b * C2[:n]), 99.)
                acc = acc + tpl.deficit(z)
            d[ii[:n]] = acc / len(trig)
            continue
        ii = np.where((texp_arr == e) & (np.abs(dt) < lim))[0]
        if not len(ii): continue
        off = sub_offsets(e / stretch)
        bb = b[ii] if np.ndim(b) else b
        acc = 0.
        for o in off:
            acc = acc + tpl.deficit(zfun(dt[ii] / stretch + o, P, aR, bb))
        d[ii] = acc / len(off)
    return d


def trig_cache(dt, texp_arr, P):
    c = {}
    for e in np.unique(texp_arr):
        ii = np.where(texp_arr == e)[0]; ii = ii[np.argsort(np.abs(dt[ii]))]; trig = []
        for o in sub_offsets(e):
            ph = 2 * np.pi * (dt[ii] + o) / P; trig.append((np.sin(ph) ** 2, np.cos(ph) ** 2, np.cos(ph) > 0))
        c[e] = (ii, np.abs(dt[ii]), trig)
    return c


def t14(P, aR, b, k):
    si = np.sqrt(np.clip(1 - (b / aR) ** 2, 1e-12, None))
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


# ---------------- P8 guard, P12 injection ----------------
def flux_guard(f):
    f = np.asarray(f, float); g = np.isfinite(f)
    if g.sum() < 200: return 'few points'
    if np.median(f[g]) <= 0: return 'median <= 0'
    if np.mean(f[g] <= 0) > 0.05: return '>5% non-positive'
    return ''


def inject(lcs, P, T0, k, aR, b_ref, rate, u1, u2, depth_rate=0.0):
    """multiply a synthetic transit (b = b_ref + rate (year - 2022); deficit x max(0, 1 + depth_rate (year - 2022))) into raw pdc and sap."""
    tpl = Template(k, u1, u2, dense=True); out = []                         # v4: injected model on a 3x denser z table than the fit model,
    for L in lcs:                                                               # so copies do not share the fit's interpolation kinks
        t = L['t']; dt = (t - T0 + 0.5 * P) % P - 0.5 * P
        b = b_ref + rate * (year(t) - 2022.0)
        b = np.clip(b, 0, None)
        d = deficit(dt, np.full(len(t), L['exptime']), P, aR, b, tpl)
        if depth_rate: d = d * np.clip(1 + depth_rate * (year(t) - 2022.0), 0, None)
        M = dict(L); M['pdc'] = L['pdc'] * (1 - d); M['sap'] = L['sap'] * (1 - d)
        out.append(M)
    return out


# ---------------- P4 full-phase box scan ----------------
def running_median(t, f, win=0.75, step=None):
    step = win / 4 if step is None else step
    g = np.arange(t.min(), t.max() + step, step); med = np.full(len(g), np.nan)
    for i, c in enumerate(g):
        s = np.abs(t - c) < win / 2
        if s.sum() > 10: med[i] = np.median(f[s])
    ok = np.isfinite(med)
    if ok.sum() < 2: return np.ones_like(f)
    return np.interp(t, g[ok], med[ok])


def phase_scan(lcs, P, T0, D, sigP, others, fkey='pdc', wide=False):
    """full-phase box search over a P grid; returns dict(P, T0, snr, snr_cat, moved_min)."""
    T, F, Wt = [], [], []
    for L in lcs:
        t, f = L['t'], L[fkey]
        oth = np.zeros(len(t), bool)
        for (Pq, Tq, Dq) in others:
            ph = (t - Tq + 0.5 * Pq) % Pq - 0.5 * Pq; oth |= np.abs(ph) < 0.5 * Dq + 0.03
        tr = (np.abs((t - T0 + 0.5 * P) % P - 0.5 * P) < 0.75 * D)
        base = running_median(t[~oth & ~tr], f[~oth & ~tr], win=max(0.75, 3 * D)) if (~oth & ~tr).sum() > 50 else None
        if base is None: continue
        fb = f / np.interp(t, t[~oth & ~tr], base) - 1
        k = ~oth & np.isfinite(fb)
        s = 1.4826 * np.median(np.abs(fb[k] - np.median(fb[k])))
        if not s > 0: continue
        T.append(t[k]); F.append(fb[k]); Wt.append(np.full(k.sum(), 1 / s ** 2))
    if not T: return None
    T, F, Wt = np.concatenate(T), np.concatenate(F), np.concatenate(Wt)
    span = max(T.max() - T.min(), P)
    rng = max(5 * (sigP if np.isfinite(sigP) and sigP > 0 else 0), 3e-5 * P)
    stepP = 0.25 * D * P / span
    nP = int(min(401, 2 * np.ceil(rng / stepP) + 1))
    if wide:                                                                    # X3: +-0.5 % of P, step 0.25 D P / span, <= 3,001 trials
        rng = max(rng, 0.005 * P); nP = int(2 * np.ceil(rng / stepP) + 1)
        if nP > 3001: nP = 3001
    Ps = P + np.linspace(-rng, rng, nP) if nP > 1 else np.array([P])
    nb = int(min(20000, max(64, np.ceil(8 * P / D)))); wbox = max(1, int(round(nb * D / P)))
    best = (-1, P, T0); snr_cat = np.nan
    for Pt in Ps:
        ph = ((T - T0) / Pt + 0.5) % 1.0
        ib = np.minimum((ph * nb).astype(int), nb - 1)
        sw = np.bincount(ib, Wt, nb); swf = np.bincount(ib, Wt * F, nb)
        cw = np.concatenate([sw, sw[:wbox]]); cf = np.concatenate([swf, swf[:wbox]])
        Cw = np.concatenate([[0], np.cumsum(cw)]); Cf = np.concatenate([[0], np.cumsum(cf)])
        W = Cw[wbox:wbox + nb] - Cw[:nb]; Fs = Cf[wbox:wbox + nb] - Cf[:nb]
        with np.errstate(invalid='ignore', divide='ignore'):
            snr = np.where(W > 0, -Fs / np.sqrt(W), 0)
        j = int(np.argmax(snr))
        if Pt == Ps[len(Ps) // 2]:
            jc = int(((0.5 - 0.5 * wbox / nb) * nb)) % nb; snr_cat = float(np.max(snr[max(0, jc - wbox):jc + wbox + 1]))
        if snr[j] > best[0]:
            phc = (j + 0.5 * wbox) / nb - 0.5
            best = (float(snr[j]), float(Pt), float(T0 + phc * Pt))
    snr, Pb, T0b = best
    # re-reference T0b to the epoch nearest the catalogue T0 (no shift of more than half a period)
    n = np.round((T0b - T0) / Pb); T0b = T0b - n * Pb
    return dict(P=Pb, T0=T0b, snr=snr, snr_cat=snr_cat, moved_min=float((T0b - T0) * 1440), dP=float(Pb - P), nP=int(nP))


# ---------------- windows (tdlib copy, carries pdc and sap) ----------------
def windows(lcs, P, T0, D_d, others, half=None):
    half = max(0.2, 0.5 * D_d + 0.15) + 0.06 if half is None else half
    segs = []
    for L in lcs:
        t = L['t']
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
            tt, oo = t[sel], oth[sel]
            intr = np.abs(tt - tc) < 0.5 * D_d
            pre = (tt < tc - 0.5 * D_d - 0.01) & ~oo; post = (tt > tc + 0.5 * D_d + 0.01) & ~oo
            cov = (intr & ~oo).sum() / max(1, D_d / cad)
            if cov > 0.8 and pre.sum() * cad > 0.04 and post.sum() * cad > 0.04:
                k = ~oo
                segs.append(dict(sector=int(L['sector']), prov=L['prov'], epoch=int(n), tc_lin=tc, t=tt[k], pdc=L['pdc'][sel][k],
                                 sap=L['sap'][sel][k], exptime=float(L['exptime']), crowd=L.get('crowd', np.nan),
                                 mask_pdc=np.ones(k.sum(), bool), mask_sap=np.ones(k.sum(), bool)))
    return segs


# ---------------- P2 fast profiled statistics ----------------
class Fast:
    """segments with per-transit quadratic baselines profiled analytically; transit additive with depth scale A."""

    def __init__(self, segs, tcs, fkey='pdc', sig=None):
        self.segs, self.fkey = segs, fkey
        dt, f, w, ex, sid = [], [], [], [], []
        for i, s in enumerate(segs):
            m = s['mask_' + fkey]
            d = s['t'][m] - tcs[i]; ff = s[fkey][m]
            sg = sig[i] if sig is not None else np.std(np.diff(ff)) / np.sqrt(2)
            dt.append(d); f.append(ff); w.append(np.full(m.sum(), 1 / max(sg, 1e-7) ** 2)); ex.append(np.full(m.sum(), s['exptime'])); sid.append(np.full(m.sum(), i))
        self.dt = np.concatenate(dt); self.f = np.concatenate(f); self.w = np.concatenate(w); self.ex = np.concatenate(ex)
        self.sid = np.concatenate(sid); self.nseg = len(segs)
        self.st = np.searchsorted(self.sid, np.arange(self.nseg))
        X = np.vstack([np.ones_like(self.dt), self.dt, self.dt ** 2]).T; self.X = X
        wX = X * self.w[:, None]
        XtWX = np.add.reduceat(wX[:, :, None] * X[:, None, :], self.st, axis=0)
        self.G = np.linalg.inv(XtWX + 1e-18 * np.eye(3))
        self.Fv = np.add.reduceat(wX * self.f[:, None], self.st, axis=0)
        fWf = np.add.reduceat(self.w * self.f * self.f, self.st)
        self.Pf2_seg = fWf - np.einsum('si,sij,sj->s', self.Fv, self.G, self.Fv)
        self.Pf2 = float(self.Pf2_seg.sum()); self.n = len(self.f)

    def stats(self, d):
        wd = self.w * d
        Dv = np.add.reduceat(self.X * wd[:, None], self.st, axis=0)
        dWd = np.add.reduceat(wd * d, self.st); fWd = np.add.reduceat(wd * self.f, self.st)
        fPd = float(np.sum(fWd - np.einsum('si,sij,sj->s', self.Fv, self.G, Dv)))
        dPd = float(np.sum(dWd - np.einsum('si,sij,sj->s', Dv, self.G, Dv)))
        return fPd, dPd

    def chi2(self, d):
        """returns chi2_fixA, chi2_freeA, A_hat"""
        fPd, dPd = self.stats(d)
        c_fix = self.Pf2 + 2 * fPd + dPd
        if dPd <= 0: return c_fix, self.Pf2, 0.0
        A = -fPd / dPd
        c_free = self.Pf2 - fPd * fPd / dPd if A > 0 else self.Pf2
        return c_fix, c_free, max(A, 0.0)

    def resid_sig(self, d, A=1.0):
        """robust per-segment residual scatter after profiling (for clipping/weights)."""
        r = self.f + A * d
        out = []
        for i in range(self.nseg):
            a, e = self.st[i], (self.st[i + 1] if i + 1 < self.nseg else self.n)
            X = self.X[a:e]; w = self.w[a:e]; c = self.G[i] @ (X * w[:, None]).T @ r[a:e]
            rr = r[a:e] - X @ c; out.append(rr)
        return out


def model_d(F, P, aR, b, tpl, stretch=1.0, dt=None):
    if dt is None and stretch == 1.0 and not np.ndim(b) and getattr(F, 'use_cache', False):
        if getattr(F, '_tc_P', None) != P: F._tc = trig_cache(F.dt, F.ex, P); F._tc_P = P
        return deficit(F.dt, F.ex, P, aR, b, tpl, 1.0, cache=F._tc)
    return deficit(F.dt if dt is None else dt, F.ex, P, aR, b, tpl, stretch)


def clip(segs, tcs, P, aR, b, tpl, fkey, up=4.0, dn=6.0):
    F = Fast(segs, tcs, fkey); d = model_d(F, P, aR, b, tpl)
    _, _, A = F.chi2(d)
    rs = F.resid_sig(d, A if A > 0 else 1.0); sig = []; n = 0
    for i, s in enumerate(segs):
        rr = rs[i]; sg = 1.4826 * np.median(np.abs(rr - np.median(rr)))
        sig.append(sg if sg > 0 else np.std(rr))
        if not sg > 0: continue
        bad = (rr > up * sg) | (rr < -dn * sg); bad = bad | np.roll(bad, 1) | np.roll(bad, -1)
        ii = np.where(s['mask_' + fkey])[0]; s['mask_' + fkey][ii[bad]] = False; n += int(bad.sum())
    return n


def seg_sig(segs, tcs, P, aR, b, tpl, fkey):
    F = Fast(segs, tcs, fkey); d = model_d(F, P, aR, b, tpl); _, _, A = F.chi2(d)
    rs = F.resid_sig(d, A if A > 0 else 1.0)
    return np.array([max(1.4826 * np.median(np.abs(r - np.median(r))), 1e-7) for r in rs])


# ---------------- timing (P11) ----------------
def shift_scan(segs, idx, tcs, P, aR, b, tpl, fkey, sig, half_min, step_min):
    sub = [segs[i] for i in idx]; base = tcs[idx]
    sh = np.arange(-half_min, half_min + 1e-9, step_min) / 1440.
    ch = []
    for x in sh:
        F = Fast(sub, base + x, fkey, sig[idx]); ch.append(F.chi2(model_d(F, P, aR, b, tpl))[1])
    ch = np.array(ch); j = int(np.argmin(ch))
    F0 = Fast(sub, base + sh[j], fkey, sig[idx]); dch = F0.Pf2 - ch[j]
    if 2 <= j <= len(ch) - 3:
        a = np.polyfit(sh[j - 2:j + 3], ch[j - 2:j + 3], 2)
        if a[0] > 0:
            best = -a[1] / (2 * a[0])
            if abs(best - sh[j]) <= 2 * step_min / 1440.:
                return best, 1 / np.sqrt(a[0]), True, dch
    return sh[j], np.nan, False, dch


def fit_common(segs, tcs, P, k0, aR0, b0, u0, fkey, sig, su=0.1, quick=False):
    q10, q20 = ld_u2q(*u0)
    F = Fast(segs, tcs, fkey, sig); F.use_cache = True

    def fun(th):
        k, laR, b, q1, q2 = th; aR = np.exp(laR)
        if not (0 < q1 < 1 and 0 < q2 < 1 and 0.003 < k < 0.6 and 1.2 < aR < 400 and 0 <= b < 1 + k and b < aR): return 1e30
        u1, u2 = ld_q2u(q1, q2)
        tpl = Template(k, u1, u2, coarse=True)
        return F.chi2(model_d(F, P, np.exp(laR), b, tpl))[0] + ((u1 - u0[0]) / su) ** 2 + ((u2 - u0[1]) / su) ** 2
    best = None
    for bs in ([b0] if quick else sorted(set([round(b0, 3), 0.3, 0.7, 0.95]))):
        x0 = [k0, np.log(aR0), min(bs, 0.98), q10, q20]
        r = minimize(fun, x0, method='Nelder-Mead', options=dict(maxiter=600, maxfev=600, xatol=1e-5, fatol=1e-3))
        if best is None or r.fun < best.fun: best = r
    r = minimize(fun, best.x, method='Nelder-Mead', options=dict(maxiter=800 if quick else 1000, maxfev=800 if quick else 1000, xatol=1e-6, fatol=1e-4))
    k, laR, b, q1, q2 = r.x; u1, u2 = ld_q2u(q1, q2)
    return dict(k=float(k), aR=float(np.exp(laR)), b=float(b), u1=float(u1), u2=float(u2), chi2=float(r.fun), n=F.n)


# ---------------- per-sector / per-stack b fits ----------------
def interp_interval(bgs, ch, j, s2):
    """X1: parabolic minimum of chi2(b) through the 3 nodes around the grid minimum; Delta-chi2 = s2 crossings: from that parabola
    when the crossing lies between the minimum and the first node beyond the threshold, else by linear interpolation between the
    bracketing nodes; grid edge if there is no crossing."""
    bmin, chmin, a2 = float(bgs[j]), float(ch[j]), None
    if 0 < j < len(bgs) - 1:
        x = bgs[j - 1:j + 2]; y = ch[j - 1:j + 2]
        if len(np.unique(x)) == 3:
            a = np.polyfit(x, y, 2)
            if a[0] > 0:
                bm = -a[1] / (2 * a[0])
                if x[0] <= bm <= x[2]: bmin, chmin, a2 = float(bm), float(min(np.polyval(a, bm), ch[j])), float(a[0])
    thr = chmin + s2
    out = []
    for side in (-1, 1):
        idx = np.where(bgs < bmin)[0][::-1] if side < 0 else np.where(bgs > bmin)[0]
        pb, pc = bmin, chmin; lim = float(bgs[0] if side < 0 else bgs[-1])
        for i in idx:
            if ch[i] > thr:
                if pb == bmin and a2:
                    lim = float(bmin + side * min(np.sqrt(s2 / a2), abs(bgs[i] - bmin)))
                else:
                    lim = float(pb + (bgs[i] - pb) * (thr - pc) / (ch[i] - pc)) if ch[i] != pc else float(pb)
                break
            pb, pc = float(bgs[i]), float(ch[i])
        out.append(lim)
    return bmin, chmin, min(out[0], bmin), max(out[1], bmin)


# ---------------- per-sector / per-stack b fits (bfit) ----------------
def bfit(sub, tcs_sub, sig_sub, P, k, aR, b_tpl, tpl, fkey, do_w=False, nb_grid=121):
    F = Fast(sub, tcs_sub, fkey, sig_sub); F.use_cache = True
    bmax = min(1 + k, aR - 1e-6) - 1e-4
    bg = np.linspace(0, bmax, nb_grid)
    cfix, cfree, Ah = [], [], []
    for bb in bg:
        c = F.chi2(model_d(F, P, aR, bb, tpl)); cfix.append(c[0]); cfree.append(c[1]); Ah.append(c[2])
    cfix, cfree = np.array(cfix), np.array(cfree)
    out = dict(npts=int(F.n), ntr=len(sub), dchi2_transit=float(F.Pf2 - cfree.min()))
    dof = F.n - 3 * len(sub) - 1
    for lab, ch0 in (('freeA', cfree), ('fixA', cfix)):
        j0 = int(np.argmin(ch0))
        bf = np.linspace(bg[max(0, j0 - 2)], bg[min(len(bg) - 1, j0 + 2)], 41)
        cf = []
        for bb in bf:
            c = F.chi2(model_d(F, P, aR, bb, tpl)); cf.append(c[1] if lab == 'freeA' else c[0])
        bgs = np.concatenate([bg, bf]); ch = np.concatenate([ch0, np.array(cf)]); o = np.argsort(bgs); bgs, ch = bgs[o], ch[o]
        u = np.concatenate([[True], np.diff(bgs) > 1e-9]); bgs, ch = bgs[u], ch[u]          # v4: drop duplicate nodes (coarse = fine end/mid points)
        j = int(np.argmin(ch)); Tg = t14(P, aR, bgs, k) * 1440
        edge = bool(abs(bgs[j]) < 1e-12 or abs(bgs[j] - bg[-1]) < 1e-12)
        s2 = max(1.0, ch[j] / max(dof, 1))
        bmin, chmin, blo, bhi = interp_interval(bgs, ch, j, s2)                  # X1
        T14m = float(t14(P, aR, bmin, k) * 1440); Tlo = float(t14(P, aR, bhi, k) * 1440); Thi = float(t14(P, aR, blo, k) * 1440)
        jj = min(max(j, 1), len(bgs) - 1); gfl = abs(Tg[jj] - Tg[jj - 1]) / np.sqrt(12.)
        Ah = F.chi2(model_d(F, P, aR, bmin, tpl)); _, dPd = F.stats(model_d(F, P, aR, bmin, tpl))
        out[lab] = dict(b=float(bmin), b_lo=float(blo), b_hi=float(bhi), T14=T14m, T14_lo=min(Tlo, T14m), T14_hi=max(Thi, T14m), T14_grid_floor=float(gfl),
                        chi2red=float(chmin / max(dof, 1)), edge=edge, edge_lo=bool(edge and bgs[j] < 0.5), b_node=float(bgs[j]),
                        A=float(Ah[2]), A_err=float(np.sqrt(s2 / dPd)) if dPd > 0 else float('nan'))
    dt_ = model_d(F, P, aR, b_tpl, tpl); ct = F.chi2(dt_); _, dPt = F.stats(dt_)        # X2: depth scale at the template b (shape fixed)
    s2t = max(1.0, ct[1] / max(dof, 1)); fPt, _ = F.stats(dt_)
    out['Atpl'] = dict(A=float(-fPt / dPt) if dPt > 0 else float('nan'), A_err=float(np.sqrt(s2t / dPt)) if dPt > 0 else float('nan'))
    if do_w:
        wg = np.linspace(0.6, 1.5, 31)
        cw = np.array([F.chi2(model_d(F, P, aR, b_tpl, tpl, stretch=w))[1] for w in wg]); jw = int(np.argmin(cw))
        wf = np.linspace(wg[max(0, jw - 1)], wg[min(len(wg) - 1, jw + 1)], 13)
        cf = np.array([F.chi2(model_d(F, P, aR, b_tpl, tpl, stretch=w))[1] for w in wf]); jf = int(np.argmin(cf))
        wall = np.concatenate([wg, wf]); call = np.concatenate([cw, cf])
        s2 = max(1.0, cf[jf] / max(dof, 1)); win = wall[(call - cf[jf]) / s2 <= 1]
        out['w'] = dict(w=float(wf[jf]), w_lo=float(win.min()), w_hi=float(win.max()), edge=bool(jw in (0, len(wg) - 1)))
    return out


def groups_of(years, gap_d=200.):
    o = np.argsort(years); g = np.zeros(len(years), int); cur = 0
    for a, b in zip(o[:-1], o[1:]):
        if (years[b] - years[a]) * 365.25 > gap_d: cur += 1
        g[b] = cur
    return g
