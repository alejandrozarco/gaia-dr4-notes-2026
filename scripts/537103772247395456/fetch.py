"""Load the public TESS light curves of TIC 407212972 from MAST: TESS-SPOC (sectors 58 59 78 85 86) and QLP (24 25 52).
usage: fetch.py FOLDER     (about 6 MB; writes FOLDER/sha256.txt as well, to compare with data file 07)"""
import os, sys, hashlib, urllib.request
OUT = sys.argv[1]; os.makedirs(OUT, exist_ok=True)
Z = '%016d' % 407212972; Q = '/'.join((Z[:4], Z[4:8], Z[8:12], Z[12:]))
FILES = [f'mast:HLSP/qlp/s{s:04d}/{Q}/hlsp_qlp_tess_ffi_s{s:04d}-{Z}_tess_v01_llc.fits' for s in (24, 25, 52)]
FILES += [f'mast:HLSP/tess-spoc/s{s:04d}/target/{Q}/hlsp_tess-spoc_tess_phot_{Z}-s{s:04d}_tess_v1_lc.fits' for s in (58, 59, 78, 85, 86)]
with open(os.path.join(OUT, 'sha256.txt'), 'w') as log:
    for u in FILES:
        f = os.path.join(OUT, u.split('/')[-1])
        if not os.path.exists(f):
            b = urllib.request.urlopen('https://mast.stsci.edu/api/v0.1/Download/file/?uri=' + u, timeout=120).read()
            assert b[:6] == b'SIMPLE', 'not a FITS file: ' + u
            open(f, 'wb').write(b)
        log.write(hashlib.sha256(open(f, 'rb').read()).hexdigest() + ' ' + u + '\n'); print('ok', u.split('/')[-1])
