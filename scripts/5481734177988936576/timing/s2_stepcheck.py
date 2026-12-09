"""Step check of the three-body integration (file 12): compares draw 0 integrated with RK4 step P/600 and P/1200.
usage: s2_stepcheck.py NB600.npz NB1200.npz"""
import sys, numpy as np
a, b = np.load(sys.argv[1]), np.load(sys.argv[2])
m = (a['d0_eps'] >= -38) & (a['d0_eps'] <= 100)            # epochs of the observed transits (2018-2025)
e = a['d0_eps'][m]; dT = (a['d0_T'] - b['d0_T'])[:, m] * 1440.0; dB = (a['d0_B'] - b['d0_B'])[:, m]
X = np.vstack([np.ones_like(e, float), e]).T
res = dT - (np.linalg.lstsq(X, dT.T, rcond=None)[0].T @ X.T)
pc = np.nanmax(np.abs(res), axis=1)
print(f"N-body step validation (draw 0, {dT.shape[0]} configs, epochs {e.min()}..{e.max()}): RK4 step P/{int(a['nstep'])} vs P/{int(b['nstep'])}")
print(f"max |TTV difference| after removing a line: {pc.max():.4f} min (median {np.median(pc):.4f}); max |b difference| {np.nanmax(np.abs(dB)):.2e}")
print(f"raw max |dt| (incl. linear part): {np.nanmax(np.abs(dT)):.3f} min")
