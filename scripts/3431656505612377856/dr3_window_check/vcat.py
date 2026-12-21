# Catalogue rows (own reader).
import csv, os, math
HERE = os.path.dirname(os.path.abspath(__file__))
D = os.path.join(HERE, '..', 'data')


def orbit_row():
    with open(os.path.join(D, '01_gaia_dr4_nss_two_body_orbit.csv')) as f:
        r = next(csv.DictReader(f))
    g = lambda k: float(r[k])
    out = dict(ra=g('ra'), dec=g('dec'), ra_error=g('ra_error'), dec_error=g('dec_error'),
               parallax=g('parallax'), parallax_error=g('parallax_error'), pmra=g('pmra'), pmra_error=g('pmra_error'),
               pmdec=g('pmdec'), pmdec_error=g('pmdec_error'),
               P=g('period'), P_error=g('period_error'), Tp=g('t_periastron'), Tp_error=g('t_periastron_error'),
               e=g('eccentricity'), e_error=g('eccentricity_error'), inc=g('inclination'), inc_error=g('inclination_error'),
               omega=g('arg_periastron'), omega_error=g('arg_periastron_error'), Omega=g('pos_ascending_node'),
               Omega_error=g('pos_ascending_node_error'), a0=g('semi_major_axis'), a0_error=g('semi_major_axis_error'),
               jitter=g('astrometric_jitter'), bit_index=int(r['bit_index']), solution_type=r['solution_type'],
               n_obs=int(r['astrometric_n_obs_al']), n_good=int(r['astrometric_n_good_obs_al']))
    out['corr'] = [float(x) for x in r['correlations'].strip('()').split(',')]
    return out


def source_row():
    with open(os.path.join(D, '03_gaia_dr4_gaia_source.csv')) as f:
        r = next(csv.DictReader(f))
    return r


def corr_matrix(vec, n):
    """Upper triangle, column-major: (0,1),(0,2),(1,2),(0,3),..."""
    assert len(vec) == n * (n - 1) // 2, (len(vec), n)
    C = [[1.0 if i == j else 0.0 for j in range(n)] for i in range(n)]
    k = 0
    for j in range(1, n):
        for i in range(j):
            C[i][j] = C[j][i] = vec[k]; k += 1
    return C
