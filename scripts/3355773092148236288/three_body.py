"""Three-body model of HD 47451: orbits (three_body.c), light of three discs, and what follows from a set of parameters.

Use as a program:   python three_body.py ../../data/3355773092148236288/model_best_fits.json
prints, for both ways round, the tilt, the last and first eclipse, the eclipses of 2027 and the outer eclipses of 2027 to 2029.
Times are BJD (TDB) - 2457000 as seen from the centre of mass of the solar system. Needs numpy and a C compiler (cc)."""
import ctypes, datetime, json, os, subprocess, sys, tempfile
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
RSUN = .00465046726          # au
AUD = 1731.456837            # au/d in km/s
T_REF = 2500.                # epoch of the orbital elements
BANDS = {'TESS': 0, 'V': 1, 'Hp': 2, 'KELT': 3, 'G': 4, 'MASCARA': 5, 'HI': 6}
COLOUR = np.array([0, 1, 1.05, .45, .45, .8, .45])     # place of each band between TESS (0) and V (1)
NAMES = ['P1', 'T1', 'ecosw1', 'esinw1', 'i1', 'node1', 'P2', 'T2', 'ecosw2', 'esinw2', 'i2', 'ln_m12', 'ln_q', 'ln_m3', 'ln_R1', 'ln_R2', 'ln_R3',
         'ln_S2', 'ln_S3', 'k_V', 'u1_pair', 'u2_pair', 'u1_giant', 'u2_giant', 'du1_V_pair', 'du1_V_giant']
KIND_P, KIND_T0 = 9.10061, 1479.23                     # only used to call an eclipse A or B


def _library():
    """compiles three_body.c into a temporary folder and loads it"""
    with tempfile.TemporaryDirectory() as folder:
        lib = os.path.join(folder, 'three_body.so')
        subprocess.check_call(['cc', '-O2', '-shared', '-fPIC', '-o', lib, os.path.join(HERE, 'three_body.c'), '-lm'])
        return ctypes.CDLL(lib)


LIB = _library()
_d = ctypes.c_double
_p = lambda a: a.ctypes.data_as(ctypes.c_void_p)


def load(path):
    """-> {'tilt29': parameters, 'tilt150': ..., 'tilt29_forecast': ..., 'tilt150_forecast': ...}"""
    return {k: np.array([v['parameters'][n] for n in NAMES]) for k, v in json.load(open(path))['fits'].items()}


def physical(p):
    """masses of star 1, star 2 and the giant, then the elements of both orbits with angles in radians"""
    m12, r = np.exp(p[11]), np.pi / 180
    m1 = m12 / (1 + np.exp(p[12]))
    return np.array([m1, m12 - m1, np.exp(p[13]), p[0], p[1], p[2], p[3], p[4] * r, p[5] * r, p[6], p[7], p[8], p[9], p[10] * r, 0.])


def seen(p, t, velocities=False):
    """places (au) of the three stars as seen at the sorted times t, and their velocities (au/d)"""
    t = np.ascontiguousarray(t, float)
    X, V = np.empty((len(t), 9)), np.empty((len(t), 9))
    LIB.seen(_p(physical(p)), _d(T_REF), _p(t), len(t), _p(X), _p(V))
    return (X, V) if velocities else X


def conjunctions(p, a, b):
    """closest approaches of the two stars of the pair on the sky: time, signed distance (au), speed, z2 - z1"""
    o = np.empty((9000, 4))
    return o[:LIB.conjunctions(_p(physical(p)), _d(T_REF), _d(a), _d(b), _p(o), 9000)]


def tables(p):
    """light shares and limb darkening of the three stars in each band"""
    k, s = 1 + (p[19] - 1) * COLOUR, np.minimum(COLOUR, 1)
    u1 = np.stack([p[20] + s * p[24]] * 2 + [p[22] + s * p[25]], 1)
    u2 = np.tile([p[21], p[21], p[23]], (len(COLOUR), 1))
    L = np.stack([0 * k + np.exp(2 * p[14]), np.exp(2 * p[15] + k * p[17]), np.exp(2 * p[16] + k * p[18])], 1) * (1 - u1 / 3 - u2 / 6)
    return [np.ascontiguousarray(a) for a in (L / L.sum(1)[:, None], u1, u2)]


def losses(p, X, band):
    """share of the light that is hidden at the places X"""
    L, u1, u2 = tables(p)
    R, o, X = np.exp(p[14:17]) * RSUN, np.empty(len(X)), np.ascontiguousarray(X)
    b = np.full(len(X), BANDS[band], np.int32)
    LIB.losses(_p(X), len(X), _p(b), _p(R), _p(L), _p(u1), _p(u2), _p(o))
    return o


def light(p, t, band='TESS'):
    return 1 - losses(p, seen(p, t), band)


def near_outer(p, t):
    """true where the giant touches one of the pair on the sky"""
    X, r = seen(p, t).reshape(-1, 3, 3), np.exp(p[14:17]) * RSUN
    return np.minimum(*[np.hypot(*(X[:, 2] - X[:, i])[:, :2].T) - r[2] - r[i] for i in (0, 1)]) < 0


def tilt(p):
    """angle between the two orbits at the epoch of the elements, deg"""
    i1, i2, n = np.radians(p[4]), np.radians(p[10]), np.radians(p[5])
    return np.degrees(np.arccos(np.cos(i1) * np.cos(i2) + np.sin(i1) * np.sin(i2) * np.cos(n)))


def year(t):
    return 2000 + (np.asarray(t) + 2457000 - 2451545) / 365.25


def day(y):
    return (y - 2000) * 365.25 + 2451545 - 2457000


def calendar(t):
    return (datetime.datetime(2000, 1, 1, 12) + datetime.timedelta(days=float(t) + 2457000 - 2451545)).strftime('%Y-%m-%d %H:%M')


def kind(t):
    k = (t - KIND_T0) / KIND_P
    return 'A' if abs(k - round(k)) < .25 else 'B'


def contacts(p):
    """years of the last and first contact of the discs of the pair, and of the closest approach"""
    c = conjunctions(p, -16000., 8000.)
    s, b = (np.exp(p[14]) + np.exp(p[15])) * RSUN, abs(c[:, 1])
    k = a = np.where((b < s) & (c[:, 0] < 4500.))[0][-1]
    while k + 1 < len(c) and b[k + 1:k + 80].min() < s:
        k += 1
    while a > 0 and b[a - 1] < s:
        a -= 1
    return year(c[k, 0]), year(c[a, 0]), year(c[a:k + 1, 0][np.argmin(b[a:k + 1])])


def outer_eclipses(p, a, b, band='V', least=.01):
    """times (deepest, from, to) and greatest loss of all dips deeper than `least`"""
    t = np.arange(a, b, .01)
    l = losses(p, seen(p, t), band)
    edge = np.where(np.diff(np.r_[0, l > least, 0].astype(int)))[0].reshape(-1, 2)
    return [(t[u + np.argmax(l[u:v])], t[u], t[v - 1], l[u:v].max()) for u, v in edge]


OUTER = [(4560, 4590, 'pair in front of the giant'), (4870, 4925, 'giant in front of the pair'), (5240, 5275, 'pair in front of the giant')]

if __name__ == '__main__':
    for name, p in load(sys.argv[1]).items():
        m, r = physical(p)[:3], np.exp(p[14:17])
        print('%s: tilt %.1f deg; masses %.2f %.2f %.2f Msun, radii %.2f %.2f %.2f Rsun; last eclipse %.2f, first %.1f, deepest %.1f'
              % (name, tilt(p), *m, *r, *contacts(p)))
        if 'forecast' in name:
            continue
        c = conjunctions(p, 4395., 4510.)
        for t, d in zip(c[:, 0], 1e3 * losses(p, seen(p, c[:, 0]), 'TESS')):
            print('   pair %s  %s  %.2f parts per thousand (TESS)' % (kind(t), calendar(t), d))
        for a, b, what in OUTER:
            for t, u, v, d in outer_eclipses(p, a, b):
                print('   outer  %s  deepest %s (%s to %s), %.0f per cent in V' % (what, calendar(t), calendar(u), calendar(v), 100 * d))
