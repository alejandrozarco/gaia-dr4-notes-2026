"""mast_list.py - list TESS light-curve products for TIC 318606698 (this target only)."""
import sys, warnings; warnings.filterwarnings('ignore')
from astroquery.mast import Observations
D = sys.argv[1]
obs = Observations.query_criteria(obs_collection=['TESS', 'HLSP'], target_name='318606698')
print(len(obs), 'observations')
obs[['obs_collection','provenance_name','sequence_number','t_exptime','dataproduct_type','obs_id']].write(f'{D}/data/mast_tic318606698_obs.csv', overwrite=True)
for r in obs: print(r['obs_collection'], r['provenance_name'], r['sequence_number'], r['t_exptime'], r['obs_id'])
