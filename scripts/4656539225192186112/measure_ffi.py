"""measure_ffi.py <source qlp|tess-spoc> <flux> <sectors, comma list> <tag> [inject 2019|2023|none]
Per-sector eclipse fits of TOI-124 (TIC 29831208) on full-frame light curves, with the fixed eclipse shape of data file 05
(note 8 update of 2026-12-08; data files 09 and 10).
- source qlp: QLP light curves (MAST HLSP), flux sap (SAP_FLUX, used for data files 09-10) or ksp (KSPSAP_FLUX, a check only);
  normalised per ORBITID median. Cadence 600 s (sectors 27-39) or 1800 s (sectors 1, 3-13).
- source tess-spoc: TESS-SPOC light curves (MAST HLSP), flux sap (SAP_FLUX) or pdc (PDCSAP_FLUX); normalised per segment (gaps > 1 d).
  Cadence 1800 s (sectors 1, 3-13) or 200 s (sectors 61-69).
- QUALITY == 0 and finite flux only. Windows, clipping, offset scans and the per-sector impact-parameter grid: tdlib.py, with the
  shape (k, a/R, limb darkening) fixed to the template of data file 05 (PDC) and b free per sector.
- box depth as in lc_checks.py (central half of the eclipse, per-epoch linear fit of 0.75-2 T14 out of eclipse), multiplied by the
  model ratio c of unsmeared to exposure-smeared box depth.
- inject 2019|2023: the real eclipses are masked (|dt| < 0.2 d around the linear ephemeris) and the template is injected at
  T0 + 0.30 P with the b that gives T14 = 116 (2019) or 96 (2023) min, then measured from that ephemeris (injection test of
  data file 11 (i)).
Light curves (not included) from work/data/qlp/ and work/data/tess-spoc/ (or $FFIDIR), as downloaded from MAST; writes
work/data/meas/<tag>.json. Run from the repository root."""
import sys, os, glob, json, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import tdlib as T
from astropy.io import fits
from scipy.optimize import minimize_scalar, brentq

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
DD = os.path.join(ROOT, 'data', '4656539225192186112')
W = 'work/data'
TIC = 29831208
P = 1.8428078; T0 = 2460042.199513 - 2457000.0; D_d = 1.449 / 24.     # TOI ephemeris and duration, as in measure.py
J = json.load(open(os.path.join(DD, '05_tess_per_sector_fits.json'))); TP = J['pdc']['template']
k, aR, u1, u2 = TP['k'], TP['aR'], TP['u1'], TP['u2']
TPL = T.Template(k, u1, u2); B0 = TP['b']

def load(source, sector, flux):
    d0 = os.environ.get('FFIDIR', W + '/' + source)
    if source == 'qlp':
        pat = d0 + '/hlsp_qlp_tess_ffi_s%04d-%016d_tess_v01_llc.fits' % (sector, TIC)
        col = {'sap': 'SAP_FLUX', 'ksp': 'KSPSAP_FLUX'}[flux]
    else:
        pat = d0 + '/hlsp_tess-spoc_tess_phot_%016d-s%04d_tess_v1_lc.fits' % (TIC, sector)
        col = {'sap': 'SAP_FLUX', 'pdc': 'PDCSAP_FLUX'}[flux]
    fn = glob.glob(pat)
    assert len(fn) == 1, pat
    with fits.open(fn[0], memmap=False) as h:
        assert int(h[0].header['TICID']) == TIC and int(h[0].header['SECTOR']) == sector
        d = h[1].data; t = np.array(d['TIME'], float); q = np.array(d['QUALITY']); f = np.array(d[col], float)
        o = np.array(d['ORBITID']) if source == 'qlp' else None
        cad = float(h[1].header['TIMEDEL']) * 86400.
        crowd = float(h[1].header['CROWDSAP']) if source != 'qlp' else None
        flfr = float(h[1].header['FLFRCSAP']) if source != 'qlp' else None
    exptime = cad
    for c, tol in ((200., 10.), (600., 30.), (1800., 60.)):
        if abs(cad - c) < tol: exptime = c
    g = np.isfinite(t) & np.isfinite(f) & (q == 0)
    t, f = t[g], f[g]
    if source == 'qlp':
        seg = o[g]
    else:
        seg = np.concatenate([[0], np.cumsum(np.diff(t) > 1.0)])
    for s in np.unique(seg):
        m = seg == s; f[m] = f[m] / np.median(f[m])
    lc = dict(sector=sector, t=t, f=f, e=np.full(len(f), np.nan), exptime=exptime, n_raw=int(len(g)), n_good=int(g.sum()))
    if source != 'qlp': lc.update(crowd=crowd, flfr=flfr, nseg=int(seg.max() + 1))
    return lc

def b_for_T14(T14min):
    return brentq(lambda b: T.t14(P, aR, b, k) * 1440 - T14min, 0.0, 1 + k - 1e-6)

def measure(lc, T0use=T0):
    segs = T.windows([lc], P, T0use, D_d, [], half=max(0.2, 0.5 * D_d + 0.15) + 0.06)
    if len(segs) < 2: return dict(status='too few windows', nwin=len(segs))
    D = T.Data(segs, P)
    off = T.sector_offsets(D, aR, B0, TPL, half_min=90., step_min=2.)
    s = lc['sector']; base = np.array([g['tc_lin'] for g in segs])
    D.tc = base + off[s][0]; D.build()
    for it in range(2):
        T.clip(D, aR, B0, TPL)
        cur = float(np.mean(D.tc - base))
        Ds = T.Data(segs, P); Ds.mask = D.mask; Ds.sig = D.sig.copy()
        for i in range(len(segs)): Ds.segs[i] = dict(Ds.segs[i], tc_lin=base[i] + cur)
        fine = T.sector_offsets(Ds, aR, B0, TPL, half_min=12., step_min=0.5)[s]
        D.tc = base + cur + fine[0]; D.build()
    ps = T.per_sector(D, P, k, aR, B0, u1, u2, do_w=False)[0]
    ps['tc_offset_min'] = float(np.mean(D.tc - base) * 1440)
    ps['tc_offset_err_min'] = float(fine[1] * 1440) if np.isfinite(fine[1]) else None
    ps['fine_ok'] = bool(fine[2]); ps['nwin'] = len(segs); ps['exptime'] = lc['exptime']
    # amplitude (secondary): b fixed at best, depth scale A free
    Dm = T.Data([segs[i] for i in range(len(segs))], P); Dm.mask = D.mask; Dm.sig = D.sig.copy(); Dm.tc = D.tc.copy(); Dm.build()
    dep = 1 - Dm.model(aR, ps['b'], TPL)
    r = minimize_scalar(lambda A: Dm.chi2_m(1 - A * dep), bounds=(0.0, 3.0), method='bounded', options=dict(xatol=1e-4))
    ps['A'] = float(r.x)
    # box depth (lc_checks.py definition)
    T14 = ps['T14'] / 1440.; offd = ps['tc_offset_min'] / 1440.
    t, ff = lc['t'], lc['f']
    n = np.round((t - T0use - offd) / P)
    o = np.full_like(ff, np.nan)
    for kk in np.unique(n):
        mid = T0use + kk * P + offd; w = np.abs(t - mid) < max(2.0 * T14, T14 + 0.12)
        oot = w & (np.abs(t - mid) > 0.75 * T14)
        if oot.sum() < 10 or (w & ~oot).sum() < 3: continue
        cf = np.polyfit(t[oot] - mid, ff[oot], 1); o[w] = ff[w] / np.polyval(cf, t[w] - mid)
    ph = ((t - T0use - offd) / P + 0.5) % 1 - 0.5; dt = ph * P
    cen = (np.abs(dt) < 0.25 * T14) & np.isfinite(o)
    v = 1 - o[cen]
    box = float(np.mean(v)) if len(v) >= 3 else np.nan; box_e = float(np.std(v) / np.sqrt(len(v))) if len(v) >= 3 else np.nan
    # smear correction c
    fine_t = np.linspace(-0.25 * T14, 0.25 * T14, 401)
    unsm = 1 - T.lc(fine_t, P, aR, ps['b'], TPL, T.SS(1.0))
    sm = 1 - T.lc(dt[cen], P, aR, ps['b'], TPL, T.SS(lc['exptime']))
    c = float(np.mean(unsm) / np.mean(sm)) if np.mean(sm) > 0 else np.nan
    ps.update(box_raw=box, box_raw_e=box_e, n_box=int(cen.sum()), c_smear=c, dep=box * c, dep_e=box_e * c,
              dep_amp=float(ps['A'] * np.mean(unsm)), model_box_unsmeared=float(np.mean(unsm)))
    return dict(status='ok', **ps)

if __name__ == '__main__':
    source, flux, secs, tag = sys.argv[1], sys.argv[2], [int(x) for x in sys.argv[3].split(',')], sys.argv[4]
    inj = sys.argv[5] if len(sys.argv) > 5 and sys.argv[5] != 'none' else None
    out = dict(source=source, flux=flux, template=TP, inject=inj, sectors=[])
    for s in secs:
        lc = load(source, s, flux)
        if inj:
            T14i = 116.0 if inj == '2019' else 96.0; bi = b_for_T14(T14i)
            ph = ((lc['t'] - T0) / P + 0.5) % 1 - 0.5
            keep = np.abs(ph * P) >= 0.2
            for kk in ('t', 'f', 'e'): lc[kk] = lc[kk][keep]
            T0f = T0 + 0.30 * P
            ph2 = ((lc['t'] - T0f) / P + 0.5) % 1 - 0.5
            lc['f'] = lc['f'] * T.lc(ph2 * P, P, aR, bi, TPL, T.SS(lc['exptime']))
            try: r = measure(lc, T0f)
            except Exception as e: r = dict(status='error ' + repr(e)[:200])
            fine_t = np.linspace(-0.25 * T14i / 1440, 0.25 * T14i / 1440, 401)
            r.update(sector=s, inj_T14=T14i, inj_b=bi, inj_dep=float(np.mean(1 - T.lc(fine_t, P, aR, bi, TPL, T.SS(1.0)))))
        else:
            try: r = measure(lc)
            except Exception as e: r = dict(status='error ' + repr(e)[:200])
            r['sector'] = s
        r.update({kk: lc[kk] for kk in ('n_raw', 'n_good', 'crowd', 'flfr', 'nseg') if kk in lc})
        out['sectors'].append(r)
        print(tag, s, r.get('status'), ' '.join('%s=%.4g' % (kk, r[kk]) for kk in ('year', 'T14', 'T14_lo', 'T14_hi', 'b', 'dep', 'dep_e', 'c_smear', 'tc_offset_min', 'tc_offset_err_min', 'nwin') if isinstance(r.get(kk), (float, int))), flush=True)
    os.makedirs(W + '/meas', exist_ok=True)
    json.dump(out, open(W + '/meas/%s.json' % tag, 'w'), indent=1, default=float)
