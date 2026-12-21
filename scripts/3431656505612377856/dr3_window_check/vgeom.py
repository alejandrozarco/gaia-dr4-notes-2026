# Parallax factor and nominal-scanning-law scan angle from a low-precision solar ephemeris (own code).
import math
D2R = math.pi / 180.0


def sun_geocentric(jd):
    """Low-precision (Astronomical Almanac) Sun position, equatorial J2000-ish, AU."""
    n = jd - 2451545.0
    L = (280.460 + 0.9856474 * n) % 360.0
    g = ((357.528 + 0.9856003 * n) % 360.0) * D2R
    lam = (L + 1.915 * math.sin(g) + 0.020 * math.sin(2 * g)) * D2R
    R = 1.00014 - 0.01671 * math.cos(g) - 0.00014 * math.cos(2 * g)
    eps = 23.4393 * D2R          # J2000 obliquity (equatorial frame of the catalogue)
    return (R * math.cos(lam), R * math.cos(eps) * math.sin(lam), R * math.sin(eps) * math.sin(lam))


def tangent_basis(ra, dec):
    a, d = ra * D2R, dec * D2R
    u = (math.cos(d) * math.cos(a), math.cos(d) * math.sin(a), math.sin(d))
    p = (-math.sin(a), math.cos(a), 0.0)                                   # east
    q = (-math.sin(d) * math.cos(a), -math.sin(d) * math.sin(a), math.cos(d))  # north
    return u, p, q


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def gaia_bary(jd, l2=1.01):
    s = sun_geocentric(jd)
    return tuple(-l2 * x for x in s)


def pf_al(jd, psi_deg, ra, dec, l2=1.01):
    b = gaia_bary(jd, l2)
    u, p, q = tangent_basis(ra, dec)
    da = -dot(b, p)      # parallax displacement per unit parallax, east
    dd = -dot(b, q)      # north
    s = psi_deg * D2R
    return da * math.sin(s) + dd * math.cos(s)


def nsl_scan_angles(jd, ra, dec, xi_deg=45.0):
    """Two scan-direction position angles allowed by a spin axis at xi from the Sun and perpendicular to the source
    direction; returns list of PA (deg) of z x u for both solutions (empty if geometry forbids)."""
    u, p, q = tangent_basis(ra, dec)
    b = gaia_bary(jd)
    nb = math.sqrt(dot(b, b))
    s = tuple(-x / nb for x in b)          # direction Gaia -> Sun
    su = dot(s, u)
    e1 = tuple(si - su * ui for si, ui in zip(s, u))
    ne1 = math.sqrt(dot(e1, e1)); e1 = tuple(x / ne1 for x in e1)
    e2 = cross(u, e1)
    c = math.cos(xi_deg * D2R) / math.sqrt(1 - su * su)
    if abs(c) > 1:          # just outside the nominal geometry (spin axis not exactly at 45 deg): clamp
        c = max(-1.0, min(1.0, c))
    out = []
    for sign in (+1, -1):
        phi = sign * math.acos(c)
        z = tuple(math.cos(phi) * a + math.sin(phi) * b_ for a, b_ in zip(e1, e2))
        d = cross(z, u)
        out.append(math.degrees(math.atan2(dot(d, p), dot(d, q))))
    return out
