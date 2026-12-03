import requests, re
O = 'work/review/dl/img/'
for mf, band in [(8360775, 'J'), (11107736, 'K'), (13251488, 'H')]:
    h = requests.get('http://wsa.roe.ac.uk:8080/wsa/GetImage', params=dict(database='UHSDR3', ra=201.30739, dec=54.99239, sys='J', filterID='all',
                     xsize=2.5, ysize=2.5, obsType='object', frameType='stack', mfid=mf, extNum=3), timeout=120).text
    m = re.search(r"href=['\"]([^'\"]+getImage\.cgi[^'\"]+)['\"]", h)
    if not m: print(band, 'no link'); continue
    u = m.group(1).replace('&amp;', '&').replace('getImage.cgi', 'getFImage.cgi')
    r = requests.get(u, timeout=300)
    open(O + f'uhs_{band}.fits', 'wb').write(r.content)
    print(band, r.status_code, len(r.content), r.content[:30])
