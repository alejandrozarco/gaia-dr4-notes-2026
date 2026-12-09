import sys, os, re, gzip; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import dl
FR = [(8360763,4,'J'),(8360775,3,'J'),(8314656,2,'J'),(9767434,4,'J'),(9767447,3,'J'),(11088380,2,'K'),(11107724,4,'K'),(11107736,3,'K'),
      (13268436,2,'H'),(13251476,4,'H'),(13251488,3,'H')]
for mf, ext, b in FR:
    h = dl.get('http://wsa.roe.ac.uk:8080/wsa/GetImage', None, params=dict(database='UHSDR3', ra=201.3077, dec=54.9924, sys='J', filterID='all',
               xsize=4.5, ysize=4.5, obsType='object', frameType='stack', mfid=mf, extNum=ext), text=True, timeout=300)
    m = re.search(r"href=['\"]([^'\"]+getImage\.cgi[^'\"]+)['\"]", h or '')
    if not m: print(mf, ext, 'no link'); dl.log(f'{dl.utc()}\tNOLINK\t{mf} {ext}'); continue
    u = m.group(1).replace('&amp;', '&').replace('getImage.cgi', 'getFImage.cgi')
    c = dl.get(u, None, timeout=600)
    if c is None: continue
    if c[:2] == b'\x1f\x8b': c = gzip.decompress(c)
    if c[:6] != b'SIMPLE': print(mf, 'not fits'); continue
    p = os.path.join(dl.RAW, f'uhs/uhs_{b}_{mf}_e{ext}.fits'); os.makedirs(os.path.dirname(p), exist_ok=True)
    open(p, 'wb').write(c); print(mf, ext, b, len(c), flush=True)
