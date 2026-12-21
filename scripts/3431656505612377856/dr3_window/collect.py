"""collect.py (stdlib only): key numbers of all runs from out/sim_results.json and out/runB_results.json into out/summary_numbers.txt."""
import json, os
OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'out')
R = json.load(open(OUT + '/sim_results.json')); R.update(json.load(open(OUT + '/runB_results.json')))
L = ['run | verdict | z plx, pmra, pmdec | chi2 | z0 plx, pmra, pmdec | AEN obs / pred p50 | AEN pred p2.5-p97.5 | rule AEN band']
for k, r in R.items():
    z = r['z']; z0 = r['z0']; a = r['stats']['aen']
    L.append(f"{k} | {r['verdict']} | {z['d_parallax']:+.2f}, {z['d_pmra']:+.2f}, {z['d_pmdec']:+.2f} | {r['chi2']:.2f} | "
             f"{z0['d_parallax']:+.2f}, {z0['d_pmra']:+.2f}, {z0['d_pmdec']:+.2f} | {r['aen_obs']:.3f} / {a['p50']:.3f} = {r['aen_obs'] / a['p50']:.2f} | "
             f"{a['p2.5']:.2f}-{a['p97.5']:.2f} | [{a['p2.5'] / 2:.2f}, {2 * a['p97.5']:.2f}]")
L.append('')
L.append('chi2 comparison for run B (rule): catalogue orbit (primary) %.2f; no-2016 orbit, own reference %.2f; no-2016 orbit, catalogue reference %.2f; '
         'all-data refit (B0, same code), own reference %.2f, catalogue reference %.2f' % (
             R['primary']['chi2'], R['B_drop2016_own_reference']['chi2'], R['B_drop2016_catalogue_reference']['chi2'],
             R['B0_all_data_refit_own_reference']['chi2'], R['B0_all_data_refit_catalogue_reference']['chi2']))
open(OUT + '/summary_numbers.txt', 'w').write('\n'.join(L) + '\n'); print('\n'.join(L))
