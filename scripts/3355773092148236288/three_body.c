/* Three bodies (Newton, point masses) by Taylor series about their common centre of mass, and the light lost when three limb-darkened discs
  cover each other. Units: day, au, solar mass. Axes: x along the line of
   nodes of the outer orbit, y at right angles to it on the sky, z away from the observer. Light travel time inside the system is
   included; times are those at which the light reaches the centre of mass of the solar system.
   Build:  cc -O2 -shared -fPIC -o three_body.so three_body.c -lm      (three_body.py does this) */
#include <math.h>
#include <stdlib.h>

#define G0 2.9591220828559e-4   /* G in au^3 / (Msun d^2) */
#define CC 173.1446326747       /* speed of light, au/d */
#define N 17                    /* order of the series */
#define PI 3.14159265358979323846

typedef struct { double c[3][3][N + 3]; } series;      /* c[body][axis][order] */
static const int PA[3] = {0, 0, 1}, PB[3] = {1, 2, 2};  /* the three pairs */

/* coefficients of all orders from places (order 0) and velocities (order 1) */
static void taylor(const double *m, series *s) {
    double d[3][3][N + 3], q[3][N + 3], w[3][N + 3];
    for (int n = 0; n <= N; n++) {
        for (int p = 0; p < 3; p++) {
            for (int i = 0; i < 3; i++) d[p][i][n] = s->c[PB[p]][i][n] - s->c[PA[p]][i][n];
            double u = 0;
            for (int i = 0; i < 3; i++) for (int j = 0; j <= n; j++) u += d[p][i][j] * d[p][i][n - j];
            q[p][n] = u;                                 /* distance squared */
            if (!n) w[p][0] = 1 / (u * sqrt(u));         /* distance to the power -3 */
            else {
                double z = 0;
                for (int j = 1; j <= n; j++) z += (-1.5 * j - (n - j)) * q[p][j] * w[p][n - j];
                w[p][n] = z / (n * q[p][0]);
            }
        }
        double A[3][3] = {{0}};
        for (int p = 0; p < 3; p++) for (int i = 0; i < 3; i++) {
            double z = 0;
            for (int j = 0; j <= n; j++) z += d[p][i][j] * w[p][n - j];
            A[PA[p]][i] += G0 * m[PB[p]] * z;
            A[PB[p]][i] -= G0 * m[PA[p]] * z;
        }
        for (int b = 0; b < 3; b++) for (int i = 0; i < 3; i++) s->c[b][i][n + 2] = A[b][i] / ((n + 1.) * (n + 2.));
    }
}

/* value (and derivative) of one series at h */
static double value(const double *c, double h, double *v) {
    double x = 0, y = 0;
    for (int n = N + 2; n >= 0; n--) x = x * h + c[n];
    if (v) { for (int n = N + 2; n >= 1; n--) y = y * h + n * c[n]; *v = y; }
    return x;
}

/* Kepler orbit -> relative place and velocity. Tc: time of argument of latitude 90 deg (far side); ec, es: e cos(omega), e sin(omega) */
static void kepler(double mu, double P, double Tc, double ec, double es, double I, double O, double t, double *r, double *v) {
    double e = hypot(ec, es), om = atan2(es, ec), n = 2 * PI / P, a = cbrt(mu / n / n), nu = PI / 2 - om;
    double E = atan2(sqrt(1 - e * e) * sin(nu), e + cos(nu)), M = remainder(E - e * sin(E) + n * (t - Tc), 2 * PI);
    E = M;
    for (int k = 0; k < 50; k++) E -= (E - e * sin(E) - M) / (1 - e * cos(E));
    double R = a * (1 - e * cos(E)), u = atan2(sqrt(1 - e * e) * sin(E), cos(E) - e) + om, h = sqrt(mu * a * (1 - e * e));
    double cu = cos(u), su = sin(u), cO = cos(O), sO = sin(O), cI = cos(I), sI = sin(I);
    double rh[3] = {cO * cu - sO * su * cI, sO * cu + cO * su * cI, su * sI};
    double th[3] = {-cO * su - sO * cu * cI, -sO * su + cO * cu * cI, cu * sI};
    double vr = mu / h * e * sin(u - om), vt = h / R;
    for (int i = 0; i < 3; i++) { r[i] = R * rh[i]; v[i] = vr * rh[i] + vt * th[i]; }
}

/* q: masses 1, 2, 3; then P, Tc, ec, es, i, Omega (rad) of the pair and of the outer orbit (star 3 about the centre of the pair) */
static void start(const double *q, double tr, series *s) {
    double r[3], v[3], R[3], V[3], m12 = q[0] + q[1], M = m12 + q[2];
    kepler(G0 * m12, q[3], q[4], q[5], q[6], q[7], q[8], tr, r, v);
    kepler(G0 * M, q[9], q[10], q[11], q[12], q[13], q[14], tr, R, V);
    for (int i = 0; i < 3; i++) {
        double b = -q[2] / M * R[i], bv = -q[2] / M * V[i];
        s->c[0][i][0] = b - q[1] / m12 * r[i];  s->c[0][i][1] = bv - q[1] / m12 * v[i];
        s->c[1][i][0] = b + q[0] / m12 * r[i];  s->c[1][i][1] = bv + q[0] / m12 * v[i];
        s->c[2][i][0] = m12 / M * R[i];         s->c[2][i][1] = m12 / M * V[i];
    }
    taylor(q, s);
}

static void step(const double *m, series *s, double h) {
    double x[3][3], v[3][3];
    for (int b = 0; b < 3; b++) for (int i = 0; i < 3; i++) x[b][i] = value(s->c[b][i], h, &v[b][i]);
    for (int b = 0; b < 3; b++) for (int i = 0; i < 3; i++) { s->c[b][i][0] = x[b][i]; s->c[b][i][1] = v[b][i]; }
    taylor(m, s);
}

/* places as seen: each star at the time its light left */
static void at(const series *s, double h, double *X, double *V) {
    for (int b = 0; b < 3; b++) {
        double g = h, v;
        for (int k = 0; k < 4; k++) { double z = value(s->c[b][2], g, &v); g -= (g - (h - z / CC)) / (1 + v / CC); }
        for (int i = 0; i < 3; i++) X[3 * b + i] = value(s->c[b][i], g, V ? V + 3 * b + i : 0);
    }
}

/* places X (n*9) and velocities V (n*9, may be 0) of the three stars as seen at the sorted times t; tr: epoch of the elements */
void seen(const double *q, double tr, const double *t, int n, double *X, double *V) {
    int k0 = 0;
    while (k0 < n && t[k0] < tr) k0++;
    double H = q[3] / 8, t0 = tr;
    series s0, s;
    start(q, tr, &s0);
    s = s0;
    for (int k = k0; k < n; k++) { while (t[k] > t0 + H / 2) { step(q, &s, H); t0 += H; } at(&s, t[k] - t0, X + 9 * k, V ? V + 9 * k : 0); }
    s = s0; t0 = tr;
    for (int k = k0 - 1; k >= 0; k--) { while (t[k] < t0 - H / 2) { step(q, &s, -H); t0 -= H; } at(&s, t[k] - t0, X + 9 * k, V ? V + 9 * k : 0); }
}

/* half the change of the squared distance of stars 1 and 2 on the sky */
static double approach(const double *X, const double *V) { return (X[3] - X[0]) * (V[3] - V[0]) + (X[4] - X[1]) * (V[4] - V[1]); }

/* closest approaches of stars 1 and 2 on the sky between ta and tb. out (4 each): time, signed distance, speed, z2 - z1. returns their number */
int conjunctions(const double *q, double tr, double ta, double tb, double *out, int max) {
    double h = q[3] / 8;
    int n = (int)((tb - ta) / h) + 2, c = 0, m = 0;
    double *t = malloc(8 * n), *X = malloc(72 * n), *V = malloc(72 * n), *tt = malloc(8 * n);
    for (int i = 0; i < n; i++) t[i] = ta + i * h;
    seen(q, tr, t, n, X, V);
    for (int i = 0; i + 1 < n; i++) {
        double f = approach(X + 9 * i, V + 9 * i), g = approach(X + 9 * i + 9, V + 9 * i + 9);
        if (f < 0 && g >= 0) tt[c++] = t[i] + h * f / (f - g);
    }
    for (int it = 0; it < 7; it++) {
        seen(q, tr, tt, c, X, V);
        for (int i = 0; i < c; i++) {
            double *B = V + 9 * i, w = (B[3] - B[0]) * (B[3] - B[0]) + (B[4] - B[1]) * (B[4] - B[1]), s = approach(X + 9 * i, B) / w;
            if (it < 2 && fabs(s) > .6) s = s > 0 ? .6 : -.6;
            if (it < 6) tt[i] -= s;
        }
        for (int i = 1; i < c; i++) if (tt[i] <= tt[i - 1]) tt[i] = tt[i - 1] + 1e-6;
    }
    for (int i = 0; i < c && m < max; i++) {
        double *A = X + 9 * i, *B = V + 9 * i, ux = B[3] - B[0], uy = B[4] - B[1], w = hypot(ux, uy);
        out[4 * m] = tt[i]; out[4 * m + 1] = ((A[3] - A[0]) * uy - (A[4] - A[1]) * ux) / w; out[4 * m + 2] = w; out[4 * m + 3] = A[5] - A[2]; m++;
    }
    free(t); free(X); free(V); free(tt);
    return m;
}

/* ---- light: disc k loses the sum over its rings of brightness times the length of the ring that nearer discs cover ---- */
#define NQ 20
static double gx[NQ], gw[NQ];
static int ready = 0;
static void gauss(void) {
    for (int i = 0; i < NQ; i++) {
        double x = cos(PI * (i + .75) / (NQ + .5)), dp = 1;
        for (int it = 0; it < 100; it++) {
            double a = 1, b = x;
            for (int k = 2; k <= NQ; k++) { double c = ((2 * k - 1) * x * b - (k - 1) * a) / k; a = b; b = c; }
            dp = NQ * (x * b - a) / (x * x - 1);
            double e = b / dp;
            x -= e;
            if (fabs(e) < 1e-16) break;
        }
        gx[i] = x; gw[i] = 2 / ((1 - x * x) * dp * dp);
    }
    ready = 1;
}

/* angle of the ring of radius r that lies under the n circles (distance d, direction ph, radius R) */
static double covered(double r, int n, const double *d, const double *ph, const double *R) {
    double a[4], b[4], S = 0, e = -1;
    int m = 0;
    for (int j = 0; j < n; j++) {
        if (d[j] + r <= R[j]) return 2 * PI;
        if (fabs(d[j] - r) >= R[j]) continue;
        double c = (r * r + d[j] * d[j] - R[j] * R[j]) / (2 * r * d[j]);
        if (c >= 1) continue;
        if (c <= -1) return 2 * PI;
        double h = acos(c), lo = ph[j] - h, hi = ph[j] + h, k = floor(lo / (2 * PI)) * 2 * PI;
        lo -= k; hi -= k;
        if (hi > 2 * PI) { a[m] = lo; b[m++] = 2 * PI; a[m] = 0; b[m++] = hi - 2 * PI; }
        else { a[m] = lo; b[m++] = hi; }
    }
    for (int i = 0; i < m; i++) for (int j = i + 1; j < m; j++) if (a[j] < a[i]) { double z = a[i]; a[i] = a[j]; a[j] = z; z = b[i]; b[i] = b[j]; b[j] = z; }
    for (int i = 0; i < m; i++) { double l = a[i] > e ? a[i] : e; if (b[i] > l) S += b[i] - l; if (b[i] > e) e = b[i]; }
    return S;
}

/* share of the total light that is hidden. X: places; R: radii (au); L: light shares; u1, u2: limb darkening 1 - u1 (1-mu) - u2 (1-mu)^2 */
static double hidden(const double *X, const double *R, const double *L, const double *u1, const double *u2) {
    double T = 0;
    for (int k = 0; k < 3; k++) {
        double d[2], ph[2], Q[2], e[12], S = 0;
        int n = 0, m = 0;
        for (int j = 0; j < 3; j++) if (j != k && X[3 * j + 2] < X[3 * k + 2]) {
            double x = X[3 * j] - X[3 * k], y = X[3 * j + 1] - X[3 * k + 1], D = hypot(x, y);
            if (D < R[j] + R[k]) { d[n] = D; ph[n] = atan2(y, x); Q[n++] = R[j]; }
        }
        if (!n) continue;
        /* radii where the covered length has a kink: integrate between them */
        e[m++] = 0; e[m++] = R[k];
        for (int j = 0; j < n; j++) { double z = fabs(d[j] - Q[j]); if (z < R[k]) e[m++] = z; z = d[j] + Q[j]; if (z < R[k]) e[m++] = z; }
        if (n == 2) {
            double x1 = d[0] * cos(ph[0]), y1 = d[0] * sin(ph[0]), dx = d[1] * cos(ph[1]) - x1, dy = d[1] * sin(ph[1]) - y1, D = hypot(dx, dy);
            double a = (D * D + Q[0] * Q[0] - Q[1] * Q[1]) / (2 * D), h2 = Q[0] * Q[0] - a * a;
            if (h2 > 0 && D > 0) for (int s = -1; s < 2; s += 2) {
                double h = sqrt(h2), z = hypot(x1 + a * dx / D - s * h * dy / D, y1 + a * dy / D + s * h * dx / D);
                if (z < R[k]) e[m++] = z;
            }
        }
        for (int i = 0; i < m; i++) for (int j = i + 1; j < m; j++) if (e[j] < e[i]) { double z = e[i]; e[i] = e[j]; e[j] = z; }
        for (int g = 0; g + 1 < m; g++) {
            double a = e[g], b = e[g + 1];
            if (b - a < 1e-14 || covered(.5 * (a + b), n, d, ph, Q) == 0) continue;
            for (int i = 0; i < NQ; i++) {
                double s = .5 * PI * gx[i], r = .5 * (a + b) + .5 * (b - a) * sin(s), J = .25 * PI * (b - a) * cos(s) * gw[i];
                double x = r / R[k], mu = sqrt(fmax(0, (1 - x) * (1 + x)));
                S += J * r * (1 - u1[k] * (1 - mu) - u2[k] * (1 - mu) * (1 - mu)) * covered(r, n, d, ph, Q);
            }
        }
        T += L[k] * S / (PI * R[k] * R[k] * (1 - u1[k] / 3 - u2[k] / 6));
    }
    return T;
}

/* n places; b: band of each; L, u1, u2: tables with 3 values for each band */
void losses(const double *X, int n, const int *b, const double *R, const double *L, const double *u1, const double *u2, double *o) {
    if (!ready) gauss();
    for (int i = 0; i < n; i++) o[i] = hidden(X + 9 * i, R, L + 3 * b[i], u1 + 3 * b[i], u2 + 3 * b[i]);
}
