import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import dl
for ver in ['allwise', 'neo1', 'neo11']:
    for b in ['w1', 'w2']:
        u = f'https://portal.nersc.gov/project/cosmo/data/unwise/{ver}/unwise-coadds/fulldepth/201/2017p545/unwise-2017p545-{b}-img-m.fits'
        x = dl.get(u, f'unwise/{ver}_2017p545_{b}_img_m.fits', timeout=600); print(ver, b, None if x is None else len(x), flush=True)
        u2 = u.replace('-img-m.fits', '-frames.fits')
        if ver != 'allwise': x = dl.get(u2, f'unwise/{ver}_2017p545_{b}_frames.fits', timeout=600); print(' frames', None if x is None else len(x))
