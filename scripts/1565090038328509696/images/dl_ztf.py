import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import dl, pandas as pd
d = pd.read_csv(os.path.join(dl.RAW, 'q/ztf_sci_search.tbl'), dtype={'filefracday': str})
P = {'center': '201.3077,54.9924', 'size': '420arcsec', 'gzip': 'false'}
r = pd.read_csv(os.path.join(dl.RAW, 'q/ztf_ref_search.tbl'))
for _, x in r.iterrows():
    f = int(x.field); u = f'https://irsa.ipac.caltech.edu/ibe/data/ztf/products/ref/{f // 1000:03d}/field{f:06d}/{x.filtercode}/ccd{int(x.ccdid):02d}/q{int(x.qid)}/ztf_{f:06d}_{x.filtercode}_c{int(x.ccdid):02d}_q{int(x.qid)}_refimg.fits'
    b = dl.get(u, f'ztf/ref_{f:06d}_{x.filtercode}_c{int(x.ccdid):02d}_q{int(x.qid)}.fits', params=P); print('ref', x.filtercode, None if b is None else len(b), flush=True)
for _, x in d[d.filtercode == 'zi'].iterrows():
    fd = x.filefracday; f = int(x.field)
    u = (f'https://irsa.ipac.caltech.edu/ibe/data/ztf/products/sci/{fd[:4]}/{fd[4:8]}/{fd[8:]}/'
         f'ztf_{fd}_{f:06d}_{x.filtercode}_c{int(x.ccdid):02d}_o_q{int(x.qid)}_sciimg.fits')
    b = dl.get(u, f'ztf/sci_{fd}_{f:06d}_{x.filtercode}_c{int(x.ccdid):02d}_q{int(x.qid)}.fits', params=P); print(fd, x.filtercode, None if b is None else len(b), flush=True)
