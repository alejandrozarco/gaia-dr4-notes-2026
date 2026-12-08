"""ffi_tables.py: data files 09 and 10 of note 8 (TOI-124) from the full-frame fits of measure_ffi.py, and the numbers of data
file 11 (i) that need those fits: the error factor f of the QLP light curves, the injection test and the crowding ratio.

Reads work/data/meas/<tag>.json written by measure_ffi.py (tags in the README) and data/4656539225192186112/05 and 06;
writes data/4656539225192186112/09_tess_qlp_per_sector_2020_2021.csv and 10_tess_ffi_cadence_check.csv (each value rounded once
from the unrounded fits; 09: T14 to 0.01 min, depth to 0.001 ppt; 10: T14 to 0.001 min, depth to 0.001 ppt; LF line endings) and prints the numbers.
- f: the factor on the QLP errors that makes the pooled chi2 of the 24 differences QLP 30-min - 2-min (T14 and depth, sectors
  1, 3-13) equal to 24 (bisection, rounded to 0.001); the errors of data file 09 (T14, depth, mid-time) are the statistical
  errors times f.
- injection test: medians of the recovered T14 for the eclipses injected with T14 = 116 and 96 min into the 600-s light curves.
- crowding: mean ratio of the CROWDSAP header values of the TESS-SPOC full-frame and 2-min light curves of the same sectors.
tables() returns the unrounded tables (used by trends_and_timing.py --fits)."""
import os, json, numpy as np, pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
DD = os.path.join(ROOT, 'data', '4656539225192186112')
M = 'work/data/meas'

def J(tag):
    q = pd.DataFrame(json.load(open(M + '/%s.json' % tag))['sectors'])
    assert (q.status == 'ok').all(), tag
    q['T14_e'] = (q.T14_hi - q.T14_lo) / 2
    return q

def two_min():
    S = pd.DataFrame(json.load(open(os.path.join(DD, '05_tess_per_sector_fits.json')))['pdc']['sectors']); S['T14_e'] = (S.T14_hi - S.T14_lo) / 2
    Dp = pd.read_csv(os.path.join(DD, '06_tess_per_sector_depths.csv')); Dp = Dp[Dp.flux == 'pdc'][['sector', 'dep', 'dep_e', 'crowd']]
    return S[['sector', 'year', 'T14', 'T14_e']].merge(Dp, on='sector')

def error_factor(B):
    """f from the QLP 30-min fits of sectors 1, 3-13; returns f, chi2 at f = 1, number of differences, sectors"""
    C = B.merge(J('qlp_sap_1800')[['sector', 'T14', 'T14_e', 'dep', 'dep_e']], on='sector', suffixes=('_2m', '_q'))
    def chis(f):
        return sum(float(np.sum(((C[q + '_q'] - C[q + '_2m']) / np.sqrt(C[q + '_e_2m']**2 + (f * C[q + '_e_q'])**2))**2)) for q in ('T14', 'dep'))
    n = 2 * len(C)
    if chis(1.0) <= n: return 1.0, chis(1.0), n, list(C.sector)
    lo, hi = 1.0, 20.0
    for _ in range(100):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if chis(mid) > n else (lo, mid)
    return round((lo + hi) / 2, 3), chis(1.0), n, list(C.sector)

def tables():
    """unrounded data files 09 and 10 (same columns, depths in ppt) and f"""
    B = two_min(); f = error_factor(B)[0]
    N = J('qlp_sap_600')
    t9 = pd.DataFrame(dict(sector=N.sector, year=N.year, cadence_s=N.exptime.astype(int), T14_min=N.T14, T14_err_min=f * N.T14_e,
                           depth_ppt=N.dep * 1e3, depth_err_ppt=f * N.dep_e * 1e3, tc_offset_min=N.tc_offset_min, tc_offset_err_min=f * N.tc_offset_err_min))
    def side(tag, lab):
        q = J(tag)[['sector', 'T14', 'T14_e', 'dep', 'dep_e']].copy(); q['dep'] *= 1e3; q['dep_e'] *= 1e3
        return q.rename(columns={'T14': 'T14_' + lab, 'T14_e': 'T14_%s_err' % lab, 'dep': 'depth_%s_ppt' % lab, 'dep_e': 'depth_%s_err' % lab})
    rows = []
    for secs, cad, tags in ((list(range(1, 14)), 1800, (('qlp_sap_1800', 'qlp'), ('tessspoc_sap_1800', 'tessspoc_sap'), ('tessspoc_pdc_1800', 'tessspoc_pdc'))),
                            (list(range(61, 70)), 200, (('tessspoc_sap_200', 'tessspoc_sap'), ('tessspoc_pdc_200', 'tessspoc_pdc')))):
        T = B[B.sector.isin(secs)][['sector', 'year', 'T14', 'T14_e', 'dep', 'dep_e']].copy()
        T.columns = ['sector', 'year', 'T14_2min', 'T14_2min_err', 'depth_2min_ppt', 'depth_2min_err']
        T['depth_2min_ppt'] *= 1e3; T['depth_2min_err'] *= 1e3
        for tag, lab in tags: T = T.merge(side(tag, lab), on='sector', how='inner')
        T.insert(2, 'ffi_cadence_s', cad); rows.append(T)
    cols = ['sector', 'year', 'ffi_cadence_s', 'T14_2min', 'T14_2min_err', 'depth_2min_ppt', 'depth_2min_err']
    for lab in ('qlp', 'tessspoc_sap', 'tessspoc_pdc'):
        cols += ['T14_' + lab, 'T14_%s_err' % lab, 'depth_%s_ppt' % lab, 'depth_%s_err' % lab]
    t10 = pd.concat(rows, ignore_index=True).reindex(columns=cols)
    return f, t9, t10

if __name__ == '__main__':
    B = two_min()
    f, c1, n, secs = error_factor(B)
    print('error factor f (QLP 30-min vs 2-min, sectors %s): pooled chi2 %.1f/%d at f = 1 -> f = %.3f' % (','.join(map(str, secs)), c1, n, f))
    f, t9, t10 = tables()
    o9 = t9.copy(); o9['year'] = o9.year.map('%.3f'.__mod__)
    for c, fm in (('T14_min', '%.2f'), ('T14_err_min', '%.2f'), ('depth_ppt', '%.3f'), ('depth_err_ppt', '%.3f'), ('tc_offset_min', '%+.2f'), ('tc_offset_err_min', '%.2f')):
        o9[c] = o9[c].map(fm.__mod__)
    o9.to_csv(os.path.join(DD, '09_tess_qlp_per_sector_2020_2021.csv'), index=False, lineterminator='\n')
    o10 = t10.copy(); o10['year'] = o10.year.round(2)
    for c in o10.columns[3:]:
        o10[c] = o10[c].map(lambda v, c=c: '' if not np.isfinite(v) else '%.3f' % v)   # T14 (min) and depth (ppt) with errors to 0.001
    o10.to_csv(os.path.join(DD, '10_tess_ffi_cadence_check.csv'), index=False, lineterminator='\n')
    print('wrote data files 09 (%d sectors) and 10 (%d sectors)' % (len(o9), len(o10)))
    for tag in ('qlp_sap_600_inj2019', 'qlp_sap_600_inj2023'):
        q = J(tag); print('injection %s: %d sectors, T14 injected %.0f min, recovered median %.1f min' % (tag, len(q), q.inj_T14.iloc[0], q.T14.median()))
    for tag in ('tessspoc_sap_1800', 'tessspoc_sap_200'):
        q = J(tag).merge(B[['sector', 'crowd']], on='sector', suffixes=('', '_2m'))
        print('CROWDSAP %s / 2-min: mean %.3f (%d sectors)' % (tag, np.mean(q.crowd / q.crowd_2m), len(q)))
