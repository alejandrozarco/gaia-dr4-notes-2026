import sys
from astropy.io import fits
for p in sys.argv[1:]:
    h = fits.open(p)
    for i, x in enumerate(h):
        hd = x.header
        print(p.split('/')[-1], i, x.data.shape if x.data is not None else None,
              {k: hd.get(k) for k in ['MJD-OBS', 'MJD', 'DATE-OBS', 'TAI', 'EXPTIME', 'EXPOSURE', 'MAGZP', 'MAGZPT', 'ZPT_OBS', 'FPA.ZP', 'HIERARCH FPA.ZP', 'SATURATE', 'SATURATION', 'SEESING', 'SEEING', 'NMGY', 'BUNIT', 'CTYPE1', 'FPA.OBS', 'GAIN', 'CELL.SATURATION', 'BSOFTEN', 'BOFFSET'] if k in hd})
