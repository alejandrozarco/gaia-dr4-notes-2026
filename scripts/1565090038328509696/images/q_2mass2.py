import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import dl
for ds in ['full/full', 'sixxfull/sixxfull', 'allsky/allsky']:
    t = dl.get(f'https://irsa.ipac.caltech.edu/ibe/search/twomass/{ds}', f'q/2mass_ibe_{ds.split("/")[0]}.tbl',
               params={'POS': '201.30740,54.99696', 'columns': 'fname,ordate,hemisphere,scanno,filter,ut_date,ut,magzp,crval1,crval2'}, text=True)
    print(ds, '\n'.join(l for l in (t or 'FAIL').splitlines() if not l.startswith('\\'))[:1500])
