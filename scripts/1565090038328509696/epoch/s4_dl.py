import sys, os, time, io, zipfile
import requests  # the original run used a logged-in archive session; these public tables are also served without a login
s = requests.Session()
d=sys.argv[1]
for sid in sys.argv[2:]:
    out=f'{d}/EPOCH_ASTROMETRY_DR4_{sid}.xml'
    if os.path.exists(out) and os.path.getsize(out)>5000: print('have',out, flush=True); continue
    for k in range(5):
        try:
            r=s.post('https://gea.esac.esa.int/data-server/data', data={'RETRIEVAL_TYPE':'EPOCH_ASTROMETRY','ID':sid,'RELEASE':'Gaia DR4',
                     'DATA_STRUCTURE':'DATAMODEL_GAIA','FORMAT':'votable','VALID_DATA':'false'}, timeout=(20,900))
        except Exception as e:
            print(time.strftime('%H:%M:%S'), sid, 'try',k,type(e).__name__, flush=True); time.sleep(30*(k+1)); continue
        print(time.strftime('%H:%M:%S'), sid, r.status_code, r.headers.get('content-type'), len(r.content), flush=True)
        c=r.content
        if c[:2]==b'PK':
            z=zipfile.ZipFile(io.BytesIO(c)); names=z.namelist(); print(' zip', names, flush=True)
            c=z.read([x for x in names if x.endswith('.xml')][0])
        if r.status_code==200 and len(c)>5000:
            open(out,'wb').write(c); break
        print(c[:800], flush=True); time.sleep(30*(k+1))
print('DONE', flush=True)
