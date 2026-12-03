"""Minimal parser for VizieR asu-tsv downloads (header, units, dashes, data)."""
import pandas as pd, numpy as np, io, re

def read_tsv(path):
    lines = [l.rstrip('\n') for l in open(path, encoding='utf-8', errors='replace')]
    body = [l for l in lines if not l.startswith('#') and l.strip() != '']
    hdr = body[0].split('\t')
    data = []
    for l in body[1:]:
        if set(l.replace('\t', '').strip()) <= set('-') :
            continue
        f = l.split('\t')
        if len(f) != len(hdr):
            continue
        data.append([x.strip() for x in f])
    # first data row may be units row
    df = pd.DataFrame(data, columns=hdr)
    # drop units row (heuristic: row 0 contains unit tokens only)
    if len(df) and all((x == '' or re.match(r'^[A-Za-z"\[\]/:\.\-\(\)0-9\*\^ ]+$', x) and not re.match(r'^[-+]?\d', x)) for x in df.iloc[0]):
        if not any(re.match(r'^[-+]?\d', x) for x in df.iloc[0]):
            df = df.iloc[1:].reset_index(drop=True)
    return df

def num(s):
    return pd.to_numeric(s, errors='coerce')

def spt_num(s):
    """M0=10 ... M9=19, L0=20, T0=30. Returns nan if unparsable."""
    if s is None: return np.nan
    m = re.match(r'^\s*(?:sd|esd|d)?([MLTY])\s*(\d+(?:\.\d+)?)', str(s))
    if not m: return np.nan
    base = {'M': 10, 'L': 20, 'T': 30, 'Y': 40}[m.group(1)]
    return base + float(m.group(2))
