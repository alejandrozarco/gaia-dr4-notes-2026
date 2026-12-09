"""transit_chain.py -- the per-sector transit fitting chain used by c2_prewhiten_refit.py: functions split3() and chain(),
copied unchanged from the search's run_target.py (the light-curve download and batch code of that file are not needed here).
Uses ../timing/dtchain.py for the transit model and fits."""
import os, sys, time, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'timing'))
import dtchain as C


def split3(years, ntr):
    o = np.argsort(years); c = np.cumsum(np.asarray(ntr)[o]); tot = c[-1]
    lab = np.zeros(len(years), int)
    for j, i in enumerate(o): lab[i] = min(2, int(3 * (c[j] - 0.5 * np.asarray(ntr)[i]) / tot))
    return lab


def chain(lcs, P, T0, sigP, D_d, dep, b0, teff, others, ttv=False, do_w=True, fixed=None):
    R = dict(status='ok'); t0 = time.time()
    if len(lcs) < (1 if fixed else 2): return dict(status='too few sectors')
    sc = C.phase_scan(lcs, P, T0, D_d, sigP, others) if not fixed else None
    if sc is not None and (not sc['snr_cat'] >= 7 or sc['snr_cat'] < 0.5 * sc['snr']):     # X3: weak catalogue phase -> +-0.5 % P scan
        sw = C.phase_scan(lcs, P, T0, D_d, sigP, others, wide=True); R['scan_narrow'] = sc; R['scan_wide_used'] = True
        alias = sw is not None and any(np.isfinite(o[0]) and o[0] > 0 and any(abs(sw['P'] * q / o[0] - 1) < 0.01 for q in (0.5, 1.0, 2.0)) for o in others)
        R['scan_wide'] = dict(sw or {}, alias_of_other=bool(alias))
        if sw is not None and sw['snr'] > sc['snr'] and not alias: sc = sw          # guard: never move onto a known neighbour's period (x1/2, 1, 2)
    R['scan'] = sc
    if sc is not None and sc['snr'] >= 7 and abs(sc['moved_min']) > 0:
        P, T0 = sc['P'], sc['T0']; R['ephem_src'] = 'scan'
    else:
        R['ephem_src'] = 'catalogue (scan weak)'
    R['P'], R['T0'] = P, T0
    segs = C.windows(lcs, P, T0, D_d, others)
    if len(segs) < (1 if fixed else 3): R['status'] = 'too few windows'; R['nwin'] = len(segs); return R
    k0 = np.sqrt(max(dep, 50) * 1e-6)
    b_init = b0 if np.isfinite(b0) and b0 < 1 else 0.4
    aR0 = float(np.clip(P / (np.pi * D_d) * np.sqrt(max((1 + k0) ** 2 - b_init ** 2, 0.05)), 1.5, 300))
    u0 = C.ld_guess(teff)
    tcs = np.array([s['tc_lin'] for s in segs]); sec = np.array([s['sector'] for s in segs])
    sig = np.array([max(np.std(np.diff(s['pdc'])) / np.sqrt(2), 1e-7) for s in segs])
    tpl = C.Template(k0, *u0)
    for s in np.unique(sec):                                                    # coarse per-sector shift (+-90 min)
        idx = np.where(sec == s)[0]
        sh = C.shift_scan(segs, idx, tcs, P, aR0, b_init, tpl, 'pdc', sig, 90., 2.)
        tcs[idx] += sh[0]
    if fixed:
        c = dict(k=fixed['k'], aR=fixed['aR'], b=fixed['b'], u1=fixed['u1'], u2=fixed['u2'])
        tcs = np.array([s['tc_lin'] for s in segs]); tpl = C.Template(c['k'], c['u1'], c['u2'])
        for s in np.unique(sec):
            idx = np.where(sec == s)[0]
            tcs[idx] += C.shift_scan(segs, idx, tcs, P, c['aR'], c['b'], tpl, 'pdc', sig, 90., 2.)[0]
    else:
        c = C.fit_common(segs, tcs, P, k0, aR0, b_init, u0, 'pdc', sig)
    tsel = np.arange(len(segs)); R['tpl_src'] = 'all'
    if not fixed:                                                               # X2: template from the strongest epoch group
        gy = C.groups_of(np.array(C.year(tcs))); tplg = C.Template(c['k'], c['u1'], c['u2']); gi = []
        for g in np.unique(gy):
            idx = np.where(gy == g)[0]; F = C.Fast([segs[i] for i in idx], tcs[idx], 'pdc', sig[idx])
            d = C.model_d(F, P, c['aR'], c['b'], tplg); fPd, dPd = F.stats(d)
            if dPd <= 0: continue
            A = -fPd / dPd; ch = F.chi2(d); s2 = max(1.0, ch[1] / max(F.n - 3 * len(idx) - 1, 1))
            gi.append(dict(g=int(g), n=int(len(idx)), A=float(A), A_err=float(np.sqrt(s2 / dPd)), dchi2=float(fPd * fPd / dPd) if A > 0 else 0.0))
        R['group_depth'] = gi
        if len(gi) >= 2:
            gr = max(gi, key=lambda x: x['dchi2'])                                  # strongest group = depth reference
            low = [x for x in gi if x is not gr and x['A'] < 0.6 * gr['A'] and (gr['A'] - x['A']) / np.hypot(gr['A_err'], x['A_err']) >= 4]
            trig = gr['dchi2'] >= 50 and len(low) > 0
        else:
            trig = False
        if trig:
            gs = gr['g']; tsel = np.where(gy == gs)[0]; R['tpl_src'] = 'group %d' % gs
            c = C.fit_common([segs[i] for i in tsel], tcs[tsel], P, c['k'], c['aR'], c['b'], u0, 'pdc', sig[tsel])
    fine = {}
    for it in range(2):
        tpl = C.Template(c['k'], c['u1'], c['u2'])
        C.clip(segs, tcs, P, c['aR'], c['b'], tpl, 'pdc')
        sig = C.seg_sig(segs, tcs, P, c['aR'], c['b'], tpl, 'pdc')
        for s in np.unique(sec):
            idx = np.where(sec == s)[0]
            fine[int(s)] = C.shift_scan(segs, idx, tcs, P, c['aR'], c['b'], tpl, 'pdc', sig, 12., 0.5)
            tcs[idx] += fine[int(s)][0]
        if not fixed: c = C.fit_common([segs[i] for i in tsel], tcs[tsel], P, c['k'], c['aR'], c['b'], u0, 'pdc', sig[tsel], quick=True)
    tpl = C.Template(c['k'], c['u1'], c['u2'])
    if fixed: R['combined'] = C.bfit(segs, tcs, sig, P, c['k'], c['aR'], c['b'], tpl, 'pdc', do_w=True); R['combined_year'] = float(np.mean(C.year(tcs)))
    R['template'] = c; R['T14_tpl_min'] = float(C.t14(P, c['aR'], c['b'], c['k']) * 1440); R['nwin'] = len(segs)
    R['grazing'] = bool(c['b'] > 0.9 or c['b'] + c['k'] > 1)
    base = np.array([s['tc_lin'] for s in segs])
    # ptt variant: per-transit shift around the sector solution
    tptt = tcs.copy(); nmoved = 0
    for i in range(len(segs)):
        sh = C.shift_scan(segs, np.array([i]), tcs, P, c['aR'], c['b'], tpl, 'pdc', sig, 120. if ttv else 30., 1.0)     # X3: +-120 min for TTV survivors
        if sh[2] and sh[3] >= 25: tptt[i] = tcs[i] + sh[0]; nmoved += 1
    R['ptt_moved'] = nmoved
    sigs = C.seg_sig(segs, tcs, P, c['aR'], c['b'], tpl, 'sap')
    C.clip(segs, tcs, P, c['aR'], c['b'], tpl, 'sap'); sigs = C.seg_sig(segs, tcs, P, c['aR'], c['b'], tpl, 'sap')
    rows = []
    for s in np.unique(sec):
        idx = np.where(sec == s)[0]; sub = [segs[i] for i in idx]
        row = dict(sector=int(s), prov=segs[idx[0]]['prov'], exptime=segs[idx[0]]['exptime'], crowd=segs[idx[0]]['crowd'],
                   year=float(np.mean(C.year(tcs[idx]))), ntr=int(len(idx)), tc_off_min=float(np.mean(tcs[idx] - base[idx]) * 1440),
                   tc_off_err_min=float(fine[int(s)][1] * 1440) if np.isfinite(fine[int(s)][1]) else None)
        if not ttv:
            row['sec'] = C.bfit(sub, tcs[idx], sig[idx], P, c['k'], c['aR'], c['b'], tpl, 'pdc', do_w=do_w)
            row['sap'] = C.bfit(sub, tcs[idx], sigs[idx], P, c['k'], c['aR'], c['b'], tpl, 'sap')
        row['ptt'] = C.bfit(sub, tptt[idx], sig[idx], P, c['k'], c['aR'], c['b'], tpl, 'pdc', do_w=(do_w and ttv))
        if ttv: row['sap'] = C.bfit(sub, tptt[idx], sigs[idx], P, c['k'], c['aR'], c['b'], tpl, 'sap')
        rows.append(row)
    R['sectors'] = rows
    # 3-stack (veto only)
    yrs = np.array([r['year'] for r in rows]); ntr = np.array([r['ntr'] for r in rows])
    if len(rows) >= 3:
        lab = split3(yrs, ntr); st = []
        tuse = tptt if ttv else tcs
        for j in range(3):
            ss = [r['sector'] for r, l in zip(rows, lab) if l == j]
            idx = np.where(np.isin(sec, ss))[0]
            if len(idx) == 0: continue
            f = C.bfit([segs[i] for i in idx], tuse[idx], sig[idx], P, c['k'], c['aR'], c['b'], tpl, 'pdc')
            st.append(dict(stack=j, sectors=[int(x) for x in ss], year=float(np.mean(C.year(tuse[idx]))), fit=f))
        R['stacks'] = st
    R['wall_s'] = time.time() - t0
    return R
