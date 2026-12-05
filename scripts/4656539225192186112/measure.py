"""measure.py <tic> <key> <P> <T0_btjd> <D_hours> <depth_ppm> <b0|nan> <teff|nan> <others_json|-> [tag]
Per-sector T14 (b-only fit on a common template) and w (stretch) for one planet, PDCSAP and SAP; slopes; leave-one-out.
Writes work/meas/<tag or tic_key>.json. Light curves from work/lc/<tic>_sNNN.npz (or $LCDIR)."""
import sys, os, glob, json, time, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import tdlib as T
W = 'work/data'  # TESS light curves (npz per sector) in work/data/lc/, output in work/data/meas/
a = sys.argv
tic, key, P, T0, Dh, dep, b0, teff = int(a[1]), a[2], float(a[3]), float(a[4]), float(a[5]), float(a[6]), float(a[7]), float(a[8])
others = json.loads(a[9]) if a[9] != '-' else []
tag = a[10] if len(a) > 10 else '%d_%s' % (tic, key)
LCDIR = os.environ.get('LCDIR', W + '/lc')
os.makedirs(W + '/meas', exist_ok=True)
t0 = time.time()

def load(flux):
    out = []
    for f in sorted(glob.glob(LCDIR + '/%d_s*.npz' % tic)):
        z = np.load(f); m = json.loads(str(z['meta']))
        fl = z[flux].astype(float); e = z[flux + 'e'].astype(float); t = z['t']
        g = np.isfinite(fl) & np.isfinite(t)
        out.append(dict(sector=m['sector'], t=t[g], f=fl[g], e=e[g], exptime=m['exptime'], crowd=m['crowd'], flfr=m['flfr'], cdpp1=m.get('cdpp1', np.nan)))
    return out

D_d = Dh / 24.
if T0 > 2400000: T0 -= 2457000.
k0 = np.sqrt(max(dep, 50) * 1e-6)
b_init = b0 if np.isfinite(b0) and b0 < 1 else 0.4
aR0 = P / (np.pi * D_d) * np.sqrt(max((1 + k0) ** 2 - b_init ** 2, 0.05))
aR0 = float(np.clip(aR0, 2.0, 300))
u0 = T.ld_guess(teff)
res = dict(tic=tic, key=key, P=P, T0=T0, Dh=Dh, depth_ppm=dep, b_input=b0, teff=teff, u0=u0)

def run(flux):
    lcs = load(flux)
    meta = {int(l['sector']): dict(crowd=l['crowd'], flfr=l['flfr'], cdpp1=l['cdpp1'], exptime=l['exptime']) for l in lcs}
    segs = T.windows(lcs, P, T0, D_d, [tuple(o) for o in others], half=max(0.2, 0.5 * D_d + 0.15) + 0.06)
    if len(segs) < 3: return dict(status='too few windows', nwin=len(segs))
    D = T.Data(segs, P)
    tpl = T.Template(k0, *u0)
    # coarse per-sector offsets (+-90 min) with the initial template
    off = T.sector_offsets(D, aR0, b_init, tpl, half_min=90., step_min=2.)
    sec = np.array([s['sector'] for s in segs])
    D.tc = np.array([s['tc_lin'] + off[s['sector']][0] for s in segs]); D.build()
    c = T.fit_common(D, k0, aR0, b_init, u0)
    for it in range(2):
        tpl = T.Template(c['k'], c['u1'], c['u2'])
        T.clip(D, c['aR'], c['b'], tpl)
        base = np.array([s['tc_lin'] for s in segs])
        cur = {s: (D.tc[sec == s] - base[sec == s]).mean() for s in np.unique(sec)}
        Dtmp = D
        fine = {}
        for s in np.unique(sec):
            idx = np.where(sec == s)[0]
            Ds = T.Data([segs[i] for i in idx], P); Ds.mask = [D.mask[i] for i in idx]; Ds.sig = D.sig[idx].copy()
            for i in range(len(idx)): Ds.segs[i] = dict(Ds.segs[i], tc_lin=base[idx[i]] + cur[s])
            fine[int(s)] = T.sector_offsets(Ds, c['aR'], c['b'], tpl, half_min=12., step_min=0.5)[int(s)]
        D.tc = np.array([base[i] + cur[sec[i]] + fine[int(sec[i])][0] for i in range(len(segs))]); D.build()
        c = T.fit_common(D, c['k'], c['aR'], c['b'], u0, quick=True)
    ps = T.per_sector(D, P, c['k'], c['aR'], c['b'], c['u1'], c['u2'], do_w=(flux == 'pdc'))
    base = np.array([s['tc_lin'] for s in segs])
    for r in ps:
        r.update(meta.get(r['sector'], {}))
        r['tc_offset_min'] = float(np.mean(D.tc[sec == r['sector']] - base[sec == r['sector']]) * 1440)
        r['tc_offset_err_min'] = float(fine[r['sector']][1] * 1440) if np.isfinite(fine[r['sector']][1]) else None
    good = [r for r in ps if not r['edge_b']]
    x = np.array([r['year'] for r in good])
    regs = {}
    if len(good) >= 3:
        regs['T14'] = T.reg(x, [r['T14'] for r in good], [max(0.05, (r['T14_hi'] - r['T14_lo']) / 2) for r in good])
        regs['b'] = T.reg(x, [r['b'] for r in good], [max(1e-4, (r['b_hi'] - r['b_lo']) / 2) for r in good])
    gw = [r for r in ps if not r.get('edge_w', True)]
    if len(gw) >= 3:
        regs['w'] = T.reg([r['year'] for r in gw], [r['w'] for r in gw], [max(1e-3, (r['w_hi'] - r['w_lo']) / 2) for r in gw])
        regs['A'] = None
    loo = []
    if len(good) >= 4:
        for j in range(len(good)):
            gg = [r for i, r in enumerate(good) if i != j]
            rr = T.reg([r['year'] for r in gg], [r['T14'] for r in gg], [max(0.05, (r['T14_hi'] - r['T14_lo']) / 2) for r in gg])
            if rr: loo.append(dict(drop=good[j]['sector'], slope=rr['slope'], err=rr['err'], z=rr['z'], span=rr['span']))
    return dict(status='ok', template=c, nwin=len(segs), sectors=ps, regress=regs, loo=loo, T14_template_min=float(T.t14(P, c['aR'], c['b'], c['k']) * 1440))

for fl in ('pdc', 'sap'):
    try:
        res[fl] = run(fl)
    except Exception as e:
        res[fl] = dict(status='error ' + repr(e)[:300])
    print(tag, fl, res[fl].get('status'), json.dumps(res[fl].get('regress', {}).get('T14')), '%.0f s' % (time.time() - t0), flush=True)
json.dump(res, open(W + '/meas/%s.json' % tag, 'w'), indent=1, default=float)
