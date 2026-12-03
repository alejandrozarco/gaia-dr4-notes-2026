import requests, sys, re
cats=sys.argv[3:]; ra,dec,rs=sys.argv[1].split(',')[0],sys.argv[1].split(',')[1],sys.argv[2]
for cat in cats:
    f='data/vizcur/'+re.sub(r'[/+]','_',cat)+f'_r{rs}.tsv'
    try:
        r=requests.get('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv',params={'-source':cat,'-c':f'{ra} {dec}','-c.rs':rs,'-out.add':'_r','-sort':'_r','-out.max':'50','-out.all':''},timeout=300)
        open(f,'w').write(r.text)
        tabs=[]; cur=None; n=0
        for line in r.text.splitlines():
            if line.startswith('#Table') or line.startswith('#RESOURCE') : pass
            m=re.match(r'#Name: (\S+)',line)
            if m: cur=m.group(1); tabs.append([cur,0]); continue
            if line and not line.startswith('#') and tabs and re.match(r'^\s*[0-9.]+\t',line): tabs[-1][1]+=1
        err=[l for l in r.text.splitlines() if l.startswith('#***')][:1]
        print(cat, r.status_code, tabs, err)
    except Exception as e: print(cat,'ERR',e)
