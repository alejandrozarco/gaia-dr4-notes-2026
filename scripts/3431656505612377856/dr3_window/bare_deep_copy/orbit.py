"""orbit.py (bare_deep): DR4 orbit helpers. Monte Carlo draws from catalogue values and errors (independent Gaussians; the
correlation vector is not used), photocentre track from Thiele-Innes constants, primary RV curve, K_dark.
Time origin: DR4 t_periastron is relative to gaia_source.ref_epoch = J2017.5 (JD 2457936.875)."""
import numpy as np
JD_REF = 2457936.875   # J2017.5

def kepler_E(M, e):
    E = M + e * np.sin(M)
    for _ in range(60):
        E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    return E

def draws(o, plx_bias, n, rng, central=False):
    """o: dict-like nss_two_body_orbit row. Returns dict of arrays (n,)."""
    def g(m, s, wrap=False):
        s = s if (s is not None and np.isfinite(s)) else 0.0
        return np.full(n, m, float) if central else m + s * rng.standard_normal(n)
    d = dict(a0=g(o['semi_major_axis'], o['semi_major_axis_error']), plx=g(o['parallax'], o['parallax_error']) - plx_bias,
             P=g(o['period'], o['period_error']), e=np.clip(g(o['eccentricity'], o['eccentricity_error']), 0, 0.98),
             inc=np.radians(g(o['inclination'], o['inclination_error'])), om=np.radians(g(o['arg_periastron'], o['arg_periastron_error'])),
             Om=np.radians(g(o['pos_ascending_node'], o['pos_ascending_node_error'])), Tp=g(o['t_periastron'], o['t_periastron_error']))
    ok = (d['a0'] > 0) & (d['plx'] > 0) & (d['P'] > 0)
    return {k: v[ok] for k, v in d.items()}

def thiele_innes(d):
    a0, i, w, W = d['a0'], d['inc'], d['om'], d['Om']
    A = a0 * (np.cos(w) * np.cos(W) - np.sin(w) * np.sin(W) * np.cos(i))
    B = a0 * (np.cos(w) * np.sin(W) + np.sin(w) * np.cos(W) * np.cos(i))
    F = -a0 * (np.sin(w) * np.cos(W) + np.cos(w) * np.sin(W) * np.cos(i))
    G = -a0 * (np.sin(w) * np.sin(W) - np.cos(w) * np.cos(W) * np.cos(i))
    return A, B, F, G

def XY(t_jd, P, e, Tp):
    """t_jd (m,), P/e/Tp (n,) -> X, Y (n, m). Tp relative to J2017.5."""
    t = (np.atleast_1d(t_jd)[None, :] - JD_REF)
    M = 2 * np.pi * (t - Tp[:, None]) / P[:, None]
    E = kepler_E(np.mod(M, 2 * np.pi), e[:, None])
    return np.cos(E) - e[:, None], np.sqrt(1 - e[:, None] ** 2) * np.sin(E)

def photocentre(t_jd, d):
    """(dra*, ddec) in mas, arrays (n, m)."""
    A, B, F, G = thiele_innes(d)
    X, Y = XY(t_jd, d['P'], d['e'], d['Tp'])
    return B[:, None] * X + G[:, None] * Y, A[:, None] * X + F[:, None] * Y

def K_dark(d):
    """km/s: 2 pi a1 sin i / (P sqrt(1-e^2)) with a1 = a0/plx (AU). Lower bound on K1 if the companion's light share < its mass fraction."""
    return 29.7847 * (d['a0'] / d['plx']) * np.abs(np.sin(d['inc'])) / ((d['P'] / 365.25) * np.sqrt(1 - d['e'] ** 2))

def rv_shape(t_jd, d):
    """cos(nu + omega) + e cos(omega), (n, m); RV - gamma = s * K * shape, s = +-1 (node ambiguity)."""
    t = (np.atleast_1d(t_jd)[None, :] - JD_REF)
    M = 2 * np.pi * (t - d['Tp'][:, None]) / d['P'][:, None]
    e = d['e'][:, None]
    E = kepler_E(np.mod(M, 2 * np.pi), e)
    nu = 2 * np.arctan2(np.sqrt(1 + e) * np.sin(E / 2), np.sqrt(1 - e) * np.cos(E / 2))
    w = d['om'][:, None]
    return np.cos(nu + w) + e * np.cos(w)
