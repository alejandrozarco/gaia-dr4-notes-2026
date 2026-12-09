import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import dl
t = open(os.path.join(dl.RAW, 'q/2mass_ibe_full.tbl')).read().splitlines()
rows = [l.split() for l in t if not l.startswith('\\') and not l.startswith('|')]
for r in rows:
    fname, ordate, hemi, scanno = r[3], r[4], r[5], int(r[6])
    url = f'https://irsa.ipac.caltech.edu/ibe/data/twomass/full/full/{ordate}{hemi}/s{scanno:03d}/image/{fname}'
    b = dl.get(url, f'2mass/{fname.replace(".fits.gz", "")}_cut15.fits',
               params={'center': '201.3074,54.9970', 'size': '900arcsec', 'gzip': 'false'})
    print(fname, ordate, None if b is None else len(b), b[:9] if b else '')
