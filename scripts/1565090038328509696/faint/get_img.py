import requests, re, sys
O = sys.argv[1]; ra, de, size, tag = float(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]), sys.argv[5]
MF = [(8360775, 'J15'), (9767447, 'J17'), (11107736, 'K19'), (13251488, 'H23')] if len(sys.argv) < 7 else [(int(a.split(':')[0]), a.split(':')[1]) for a in sys.argv[6].split(',')]
for mf, band in MF:
    for ext in [3, 2, 4, 1, 5]:
        h = requests.get('http://wsa.roe.ac.uk:8080/wsa/GetImage', params=dict(database='UHSDR3', ra=ra, dec=de, sys='J', filterID='all',
                         xsize=size, ysize=size, obsType='object', frameType='stack', mfid=mf, extNum=ext), timeout=300).text
        m = re.search(r"href=['\"]([^'\"]+getImage\.cgi[^'\"]+)['\"]", h)
        if not m: print(band, ext, 'no link'); continue
        u = m.group(1).replace('&amp;', '&').replace('getImage.cgi', 'getFImage.cgi')
        r = requests.get(u, timeout=600)
        c = r.content
        if c[:2] == b'\x1f\x8b':
            import gzip; c = gzip.decompress(c)
        if c[:6] != b'SIMPLE': print(band, ext, 'not fits', c[:80]); continue
        open(f'{O}/{tag}_{band}_e{ext}.fits', 'wb').write(c); print(band, ext, len(c)); break
