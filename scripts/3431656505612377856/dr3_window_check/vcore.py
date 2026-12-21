# Small numerical core in pure python: weighted linear least squares, Kepler, Thiele-Innes, along-scan projection.
import math

D2R = math.pi / 180.0


def solve_spd(Nm, b):
    """Cholesky solve of a symmetric positive definite system; returns x and the inverse matrix."""
    n = len(Nm)
    L = [[0.0] * n for _ in range(n)]
    for i in range(n):
        for j in range(i + 1):
            s = Nm[i][j] - sum(L[i][k] * L[j][k] for k in range(j))
            if i == j:
                if s <= 0:
                    raise ValueError('matrix not positive definite')
                L[i][i] = math.sqrt(s)
            else:
                L[i][j] = s / L[j][j]

    def fwd_back(rhs):
        y = [0.0] * n
        for i in range(n):
            y[i] = (rhs[i] - sum(L[i][k] * y[k] for k in range(i))) / L[i][i]
        x = [0.0] * n
        for i in reversed(range(n)):
            x[i] = (y[i] - sum(L[k][i] * x[k] for k in range(i + 1, n))) / L[i][i]
        return x
    x = fwd_back(b)
    inv_cols = [fwd_back([1.0 if r == c else 0.0 for r in range(n)]) for c in range(n)]
    inv = [[inv_cols[c][r] for c in range(n)] for r in range(n)]
    return x, inv


def wlsq(rows, y, w=None):
    """rows: list of design rows; y: data; w: weights (1/sigma^2) or None for equal weights.
    Returns params, covariance (unscaled, = (A^T W A)^-1), residuals, chi2 (weighted sum of squares)."""
    n = len(rows[0]); m = len(rows)
    if w is None:
        w = [1.0] * m
    Nm = [[0.0] * n for _ in range(n)]
    b = [0.0] * n
    for r, yy, ww in zip(rows, y, w):
        for i in range(n):
            ri = r[i] * ww
            b[i] += ri * yy
            for j in range(i + 1):
                Nm[i][j] += ri * r[j]
    for i in range(n):
        for j in range(i):
            Nm[j][i] = Nm[i][j]
    x, cov = solve_spd(Nm, b)
    res = [yy - sum(ri * xi for ri, xi in zip(r, x)) for r, yy in zip(rows, y)]
    chi2 = sum(ww * rr * rr for ww, rr in zip(w, res))
    return x, cov, res, chi2


def kepler_E(M, e):
    M = math.fmod(M, 2 * math.pi)
    E = M if e < 0.8 else math.pi
    for _ in range(60):
        f = E - e * math.sin(E) - M
        d = f / (1 - e * math.cos(E))
        E -= d
        if abs(d) < 1e-13:
            break
    return E


def ti_from_campbell(a0, inc, omega, Omega):
    """Classical Thiele-Innes constants (angles in degrees)."""
    ci, w, O = math.cos(inc * D2R), omega * D2R, Omega * D2R
    A = a0 * (math.cos(w) * math.cos(O) - math.sin(w) * math.sin(O) * ci)
    B = a0 * (math.cos(w) * math.sin(O) + math.sin(w) * math.cos(O) * ci)
    F = -a0 * (math.sin(w) * math.cos(O) + math.cos(w) * math.sin(O) * ci)
    G = -a0 * (math.sin(w) * math.sin(O) - math.cos(w) * math.cos(O) * ci)
    return A, B, F, G


def XY(t, P, e, Tp_abs):
    M = 2 * math.pi * (t - Tp_abs) / P
    E = kepler_E(M, e)
    return math.cos(E) - e, math.sqrt(max(0.0, 1 - e * e)) * math.sin(E)


def photocentre(t, el, conv='classical'):
    """el: dict with P, e, Tp_abs (JD), A, B, F, G. Returns (d_alpha_star, d_delta) in mas.
    conv 'classical': dRA* = B X + G Y, dDec = A X + F Y  (Thiele-Innes x towards north)
    conv 'swapped'  : dRA* = A X + F Y, dDec = B X + G Y  (the formula quoted in the task text)
    conv 'flipped'  : minus classical"""
    X, Y = XY(t, el['P'], el['e'], el['Tp_abs'])
    if conv == 'classical':
        return el['B'] * X + el['G'] * Y, el['A'] * X + el['F'] * Y
    if conv == 'swapped':
        return el['A'] * X + el['F'] * Y, el['B'] * X + el['G'] * Y
    if conv == 'flipped':
        return -(el['B'] * X + el['G'] * Y), -(el['A'] * X + el['F'] * Y)
    raise ValueError(conv)


def along_scan(da, dd, psi_deg):
    """Gaia AL convention used here: w = d_alpha* sin(psi) + d_delta cos(psi) (checked against the data)."""
    p = psi_deg * D2R
    return da * math.sin(p) + dd * math.cos(p)


def five_p_row(t, psi_deg, pf, tref):
    p = psi_deg * D2R
    tau = (t - tref) / 365.25
    s, c = math.sin(p), math.cos(p)
    return [s, c, s * tau, c * tau, pf]


def percentile(xs, q):
    s = sorted(xs)
    if not s:
        return float('nan')
    k = (len(s) - 1) * q / 100.0
    f = math.floor(k); c = math.ceil(k)
    if f == c:
        return s[int(k)]
    return s[f] + (s[c] - s[f]) * (k - f)


def cholesky(Cm):
    n = len(Cm)
    L = [[0.0] * n for _ in range(n)]
    for i in range(n):
        for j in range(i + 1):
            s = Cm[i][j] - sum(L[i][k] * L[j][k] for k in range(j))
            if i == j:
                if s <= 0:
                    raise ValueError('not PD at %d (%.3g)' % (i, s))
                L[i][i] = math.sqrt(s)
            else:
                L[i][j] = s / L[j][j]
    return L
