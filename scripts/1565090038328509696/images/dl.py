"""Download helper: fetch URL to raw/<name>, log URL, bytes, sha256, UTC to out/sources.txt. Usage as module."""
import hashlib, datetime, os, time, requests
W = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RAW = os.path.join(W, 'raw'); SRC = os.path.join(W, 'out', 'sources.txt'); HOLES = os.path.join(W, 'out', 'holes.txt')
CAP = 50 * 1024 * 1024
def utc(): return datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')
def log(line, f=SRC):
    with open(f, 'a') as fh: fh.write(line.rstrip() + '\n')
def get(url, name=None, params=None, tries=3, timeout=180, text=False):
    last = None
    for k in range(tries):
        try:
            r = requests.get(url, params=params, timeout=timeout, stream=True)
            full = r.url
            if r.status_code != 200:
                last = f'HTTP {r.status_code}'; time.sleep(5 * (k + 1)); continue
            buf = b''
            for ch in r.iter_content(1 << 16):
                buf += ch
                if len(buf) > CAP: raise RuntimeError('over 50 MB cap; skipped')
            h = hashlib.sha256(buf).hexdigest()
            if name:
                p = os.path.join(RAW, name); os.makedirs(os.path.dirname(p), exist_ok=True)
                if os.path.exists(p): p = p + '.dup'
                open(p, 'wb').write(buf)
            log(f'{utc()}\tOK\t{len(buf)}\t{h}\t{name or "-"}\t{full}')
            return buf.decode('utf-8', 'replace') if text else buf
        except Exception as e:
            last = repr(e)[:200]; time.sleep(5 * (k + 1))
    log(f'{utc()}\tFAIL\t-\t-\t{name or "-"}\t{url} {params or ""}\t{last}')
    return None
