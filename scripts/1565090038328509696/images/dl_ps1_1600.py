import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import dl
L = open(os.path.join(dl.RAW, 'q/ps1_filenames.txt')).read().splitlines()[1:]
for l in L:
    f = l.split()
    filt, mjd, typ, fn, short = f[4], f[5], f[6], f[7], f[8]
    out = f'ps1_1600/{typ}_{filt}_{mjd}_{short}'
    if os.path.exists(os.path.join(dl.RAW, out)): continue
    x = dl.get('https://ps1images.stsci.edu/cgi-bin/fitscut.cgi', out,
               params={'red': fn, 'format': 'fits', 'size': 1600, 'ra': 201.3077, 'dec': 54.9924}, timeout=300)
    print(out, None if x is None else len(x), flush=True)
