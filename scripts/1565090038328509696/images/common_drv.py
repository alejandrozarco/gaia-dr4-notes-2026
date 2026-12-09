import os, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
import meas as M
def stamp_png(path, ctx, title, half_arcsec=12):
    if ctx is None: return
    sc = ctx['sc']; h = int(half_arcsec / sc); tx, ty = int(round(ctx['tx'])), int(round(ctx['ty']))
    fig, ax = plt.subplots(1, 4, figsize=(13, 3.4))
    big = int(45 / sc)
    for a, (im, t, hh) in zip(ax, [(ctx['img'], 'image (wide)', big), (ctx['img'], 'image', h), (ctx['resA'], 'A rot180 resid', h), (ctx['resB'], 'B wedge resid', h)]):
        cy0 = ty if t != 'image (wide)' else int(round((ctx['ty'] + ctx['cy']) / 2))
        st = im[max(cy0 - hh, 0):cy0 + hh + 1, max(tx - hh, 0):tx + hh + 1]
        v = st[np.isfinite(st)]
        if v.size == 0: continue
        lo, hi = np.percentile(v, [5, 99.5]) if t != 'image (wide)' else np.percentile(v, [5, 99])
        a.imshow(st, origin='lower', cmap='gray_r', vmin=lo, vmax=hi)
        a.plot(ctx['tx'] - max(tx - hh, 0), ctx['ty'] - max(cy0 - hh, 0), '+', color='r', ms=14, mew=0.8)
        a.set_title(t, fontsize=8); a.set_xticks([]); a.set_yticks([])
    fig.suptitle(title, fontsize=9); fig.tight_layout(); fig.savefig(path, dpi=90); plt.close(fig)
