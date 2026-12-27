"""figure.py POSITIONS.csv TRANSITS.csv OUT.png : orbit and Gaia residuals, from fit_orbit.py"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fit_orbit import *
from datetime import date, timedelta
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
V = table(sys.argv[1])
G = gaia(sys.argv[2])
d = fit(V, G)
x = d['x']
r0, eg, c0 = single(G)
r1, c1 = (d['gres'], d['chi2_gaia'])
YRS = lambda m: 2000 + (m - 51544.5) / 365.25
INK, SEC, GRID, AX = ('#191919', '#555555', '#e7e7e7', '#c2c2c2')
CC = ['#f47230', '#257de0', '#00b894']
MK = ['s', 'o', '^']
LB = ['HST (3 epochs)', 'VLT/NACO S13 (12 nights)', 'VLT/NACO S27 (2013)']
plt.rcParams.update({'font.size': 10.5, 'text.color': INK, 'axes.labelcolor': SEC, 'xtick.color': SEC, 'ytick.color': SEC, 'axes.edgecolor': AX, 'axes.spines.top': False, 'axes.spines.right': False, 'axes.linewidth': 0.8})
fig = plt.figure(figsize=(15, 7.6))
gs = fig.add_gridspec(2, 2, width_ratios=[1.08, 1], hspace=0.28, wspace=0.16, left=0.055, right=0.985, top=0.9, bottom=0.085)
ax = fig.add_subplot(gs[:, 0])
E = np.linspace(-np.pi, np.pi, 600)

def ell(q):
    e = q[2] ** 2 + q[3] ** 2
    return orbit(el(q), q[1] + (E - e * np.sin(E)) * q[0] / 2 / np.pi)
for q in d['S'][:60]:
    ax.plot(*ell(q), color=CC[1], lw=0.5, alpha=0.12)
ax.plot(*ell(x), color=INK, lw=1.4)
k = np.where(V[:, 5] < 2, 0, V[:, 5] - 1)
th = np.radians(V[:, 3])
X, Y = (V[:, 1] * np.sin(th), V[:, 1] * np.cos(th))
for j in range(len(V)):
    c = CC[int(k[j])]
    s_, c_ = (np.sin(th[j]), np.cos(th[j]))
    a = V[j, 2]
    b = np.radians(V[j, 4]) * V[j, 1]
    ax.plot([X[j] - a * s_, X[j] + a * s_], [Y[j] - a * c_, Y[j] + a * c_], color=c, lw=1.2)
    ax.plot([X[j] - b * c_, X[j] + b * c_], [Y[j] + b * s_, Y[j] - b * s_], color=c, lw=1.2)
for i in range(3):
    m = k == i
    ax.scatter(X[m], Y[m], s=52, marker=MK[i], color=CC[i], edgecolor='white', linewidth=1.1, zorder=5, label=LB[i])
lb = sorted([(V[j, 3], V[j, 1], (date(1858, 11, 17) + timedelta(days=V[j, 0])).strftime('%Y %b')) for j in range(len(V)) if V[j, 0] < 55000] + [(90.5, 86.5, '2013 Aug')])
A = np.array([l[0] for l in lb])
B = A.copy()
for _ in range(4000):
    for j in range(len(B) - 1):
        g = 6.6 - (B[j + 1] - B[j])
        if g > 0:
            B[j] -= g / 2
            B[j + 1] += g / 2
    B += 0.002 * (A - B)
for (a, rr, s), b in zip(lb, B):
    t, q = (np.radians(a), np.radians(b))
    R = 116
    ax.plot([(rr + 3) * np.sin(t), (R - 1) * np.sin(q)], [(rr + 3) * np.cos(t), (R - 1) * np.cos(q)], color=AX, lw=0.8, zorder=1)
    ax.text((R + 1) * np.sin(q), (R + 1) * np.cos(q), s, ha='right' if b > 12 else 'center', va='center' if b > 25 else 'bottom', fontsize=9, color=SEC)
ax.scatter([0], [0], marker='+', s=110, color=INK, zorder=6)
ax.annotate('B (brighter star)', (0, 0), xytext=(-10, 7), textcoords='offset points', ha='right', color=SEC, fontsize=9.5)
xp, yp = orbit(el(x), np.array([x[1]]))
ax.plot([0, xp[0]], [0, yp[0]], color=SEC, lw=0.9, ls=':')
ax.annotate('periastron', (xp[0], yp[0]), xytext=(9, -4), textcoords='offset points', color=SEC, fontsize=9.5)
ax.set_anchor('W')
ax.set_xlim(140, -48)
ax.set_ylim(-72, 124)
ax.set_aspect('equal', adjustable='box')
ax.grid(color=GRID, lw=0.6)
ax.set_axisbelow(True)
ax.set_xlabel('offset of C from B, east (mas)')
ax.set_ylabel('offset of C from B, north (mas)')
ax.legend(frameon=False, labelcolor=SEC, loc='center', bbox_to_anchor=(45, 24), bbox_transform=ax.transData)
ax.set_title('Relative orbit of C about B, P = %.1f d' % x[0], loc='left', fontsize=12)
lim = 1.04 * max((abs(r0) + eg).max(), (abs(r1) + eg).max())
for i, (q, c2, t) in enumerate(((r0, c0, 'Gaia DR4 along-scan residuals, single star'), (r1, c1, 'Same, with the orbital motion of the pair'))):
    a = fig.add_subplot(gs[i, 1])
    a.axhline(0, color=SEC, lw=0.9)
    a.errorbar(YRS(G[:, 0]), q, eg, fmt='o', color=CC[1], ms=5, mec='white', mew=0.6, lw=0.8)
    a.set_ylim(-lim, lim)
    a.grid(axis='y', color=GRID, lw=0.6)
    a.set_axisbelow(True)
    a.set_ylabel('along-scan residual (mas)')
    a.set_title('%s: chi2 = %.0f for %d transits' % (t, c2, len(G)), loc='left', fontsize=12)
a.set_xlabel('year')
fig.suptitle('GJ 1001BC (LHS 102BC): possible relative orbit from archive images and Gaia DR4', x=0.055, ha='left', fontsize=13)
fig.savefig(sys.argv[3], dpi=140)
