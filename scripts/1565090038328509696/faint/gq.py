import sys, io, pandas as pd
import requests  # the original run used a logged-in archive session; these public tables are also served without a login
_s = None
def q(adql, out=None):
    global _s
    if _s is None:
        _s = requests.Session()
    r = _s.post('https://gea.esac.esa.int/tap-server/tap/sync', data={'REQUEST': 'doQuery', 'LANG': 'ADQL', 'FORMAT': 'csv', 'QUERY': adql}, timeout=(20, 600))
    if r.status_code != 200:
        print('ERR', r.status_code, r.text[:800]); return None
    df = pd.read_csv(io.StringIO(r.text))
    if out: df.to_csv(out, index=False)
    return df
if __name__ == '__main__':
    O = sys.argv[1]
    for name, ra, de in [('alcor', 201.30739, 54.98783), ('mizar', 200.98246, 54.92525)]:
        d = q(f"SELECT source_id, ra, dec, ref_epoch, parallax, parallax_error, pmra, pmra_error, pmdec, pmdec_error, phot_g_mean_mag, bp_rp, ruwe FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT(ra,dec), CIRCLE({ra},{de},0.13))", O + f'/gaia_{name}_7p8am.csv')
        print(name, None if d is None else len(d))
