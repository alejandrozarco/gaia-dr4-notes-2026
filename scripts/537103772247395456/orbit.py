"""Outer orbit of Gaia DR4 537103772247395456 (rows in data file 01): distance of the giant along the line of sight in light seconds."""
import os, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); DATA = os.path.join(HERE, '..', '..', 'data', '537103772247395456')
T0G = 2457936.875 - 2457000            # J2017.5, reference time of t_periastron, as BTJD = BJD - 2457000
# gaiadr4.nss_two_body_orbit, solution SB1: period d, t_periastron d, e, omega deg, K km/s
DPAC = dict(P=671.74352, Tp=95.77997, e=.103087, w=202.33821, K=21.41125)
ERR = dict(P=.60201, Tp=4.35116, e=.0043035, w=2.42288, K=.094323)
# correlations of that row, upper triangle by columns; ASSUMED order P, systemic velocity, K, e, omega, Tp (as in DR3)
CORR = [.14520046, .3616021, -.04933531, .028232522, .03243342, -.03626397, .28244674, -.2233734, .3427037, -.09316304,
        .26638952, -.2598199, .3251558, -.087426886, .9946665]
INC, INC_ERR = 64.7994, .2726          # solution Orbital

def z(t, o=DPAC, turn=0.):
    """light seconds, positive = farther away; turn = shift of the time of periastron in days"""
    M = 2 * np.pi * (np.asarray(t, float) - T0G - o['Tp'] - turn) / o['P']; E = M + 0.
    for _ in range(40): E = E - (E - o['e'] * np.sin(E) - M) / (1 - o['e'] * np.cos(E))
    f = 2 * np.arctan2(np.sqrt(1 + o['e']) * np.sin(E / 2), np.sqrt(1 - o['e']) * np.cos(E / 2))
    a = o['K'] * o['P'] * 86400 * np.sqrt(1 - o['e'] ** 2) / 2 / np.pi / 299792.458
    return a * (1 - o['e'] ** 2) / (1 + o['e'] * np.cos(f)) * np.sin(f + np.radians(o['w']))

def draws(n, rng):
    """orbits drawn from the DPAC errors and correlations"""
    C = np.eye(6); k = 0
    for j in range(1, 6):
        for i in range(j): C[i, j] = C[j, i] = CORR[k]; k += 1
    s = np.array([ERR['P'], .06789888, ERR['K'], ERR['e'], ERR['w'], ERR['Tp']]); d = rng.multivariate_normal(np.zeros(6), C * np.outer(s, s), n)
    return [dict(P=DPAC['P'] + x[0], K=DPAC['K'] + x[2], e=max(DPAC['e'] + x[3], 0), w=DPAC['w'] + x[4], Tp=DPAC['Tp'] + x[5]) for x in d]

def masses(q, K=DPAC['K'], P=DPAC['P'], e=DPAC['e'], i=INC):
    """mass of the pair and of the giant, Msun, from q = giant / pair and the giant's orbit"""
    f = 1.036149e-7 * K ** 3 * P * (1 - e * e) ** 1.5 / np.sin(np.radians(i)) ** 3
    return f * (1 + q) ** 2, q * f * (1 + q) ** 2
