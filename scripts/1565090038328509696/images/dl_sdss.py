import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import dl
for run, cam, fld in [(3130, 6, 80), (3180, 6, 12), (3180, 6, 13)]:
    for b in 'ugriz':
        fn = f'frame-{b}-{run:06d}-{cam}-{fld:04d}.fits.bz2'
        url = f'https://data.sdss.org/sas/dr17/eboss/photoObj/frames/301/{run}/{cam}/{fn}'
        x = dl.get(url, f'sdss/{fn}')
        print(fn, None if x is None else len(x))
