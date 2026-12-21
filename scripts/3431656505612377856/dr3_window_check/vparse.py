# Independent BINARY2 VOTable reader for the DR4 epoch-astrometry file (pure python, no numpy).
# Written for the verify lane; does not use any code of the test agent.
import base64, re, struct, math, json, sys

TYPES = {'long': ('q', 8), 'double': ('d', 8), 'float': ('f', 4), 'short': ('h', 2),
         'int': ('i', 4), 'boolean': ('c', 1), 'char': ('c', 1), 'unsignedByte': ('B', 1)}


def read_votable(path):
    s = open(path, encoding='utf-8').read()
    fields = []
    for m in re.finditer(r'<FIELD([^>]*)>', s):
        attrs = dict(re.findall(r'(\w+)="([^"]*)"', m.group(1)))
        fields.append((attrs['name'], attrs['datatype'], attrs.get('arraysize'), attrs.get('unit')))
    ts = re.search(r'<TIMESYS([^>]*)/>', s)
    timesys = dict(re.findall(r'(\w+)="([^"]*)"', ts.group(1))) if ts else {}
    st = re.search(r"<STREAM encoding='base64'>(.*?)</STREAM>", s, re.S).group(1)
    raw = base64.b64decode(''.join(st.split()))
    nf = len(fields)
    nflag = (nf + 7) // 8
    rows = []
    p = 0
    while p < len(raw):
        flags = raw[p:p + nflag]; p += nflag
        row = {}
        for k, (name, dt, asz, unit) in enumerate(fields):
            isnull = (flags[k // 8] >> (7 - (k % 8))) & 1
            code, size = TYPES[dt]
            if asz is None:
                n = 1; scalar = True
            elif asz == '*':
                n = struct.unpack('>i', raw[p:p + 4])[0]; p += 4; scalar = False
            else:
                n = int(asz); scalar = False
            if dt in ('char',):
                val = raw[p:p + n].decode('ascii', 'replace'); p += n
            elif dt == 'boolean':
                b = raw[p:p + n]; p += n
                val = [{'T': True, 't': True, '1': True, 'F': False, 'f': False, '0': False}.get(chr(c), None) for c in b]
                if scalar: val = val[0]
            else:
                val = list(struct.unpack('>' + code * n, raw[p:p + size * n])); p += size * n
                if scalar: val = val[0]
            row[name] = None if isnull else val
            row['_null_' + name] = isnull
        rows.append(row)
    return fields, timesys, rows


def finite(x):
    return x is not None and isinstance(x, float) and math.isfinite(x)


if __name__ == '__main__':
    f, tsys, rows = read_votable(sys.argv[1])
    print('fields', len(f), 'rows', len(rows), 'timesys', tsys)
    for name, dt, asz, unit in f:
        print(' ', name, dt, asz, unit)
    r = rows[0]
    for k in ['source_id', 'transit_id', 'ra0', 'dec0', 'agis_source_excess_noise', 'obs_time_tcb', 'obs_time_bary_corr',
              'scan_pos_angle', 'parallax_factor_al', 'centroid_pos_al', 'centroid_pos_error_al', 'used_by_agis_al']:
        print(k, r[k])
