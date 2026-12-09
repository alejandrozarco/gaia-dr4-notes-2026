import json,sys,math
fn,=sys.argv[1:]
d=json.load(open(fn))
print('spec',{k:d['spec'][k] for k in ['key','P','depth_ppm','b0','teff','Dh']})
print('template',d['real']['template'],'T14tpl',d['real']['T14_tpl_min'])
print('sector prov exptime crowd year ntr npts dchi2 | sec.freeA T14 lo hi b A Aerr chi2red edge | sec.fixA T14 lo hi b | tc_off')
for s in d['real']['sectors']:
    f=s['sec']['freeA']; x=s['sec']['fixA']
    print(s['sector'],s['prov'],int(s['exptime']),round(s['crowd'],4) if s.get('crowd') else None,round(s['year'],3),s['ntr'],s['sec']['npts'],round(s['sec']['dchi2_transit'],1),'|',
      round(f['T14'],1),round(f['T14_lo'],1),round(f['T14_hi'],1),round(f['b'],3),round(f['A'],3),round(f['A_err'],3),round(f['chi2red'],2),f['edge'],'|',
      round(x['T14'],1),round(x['T14_lo'],1),round(x['T14_hi'],1),round(x['b'],3),'|',round(s['tc_off_min'],1),round(s['tc_off_err_min'],1))
print('stacks')
for st in d['real']['stacks']:
    f=st['fit']['freeA']; print(st['stack'],st['sectors'],round(st['year'],3),round(f['T14'],1),round(f['T14_lo'],1),round(f['T14_hi'],1),round(f['b'],3),round(f['A'],3))
print('group_depth',d['real']['group_depth'])
print('sec keys',list(d['real']['sectors'][0]['sec'].keys()), list(d['real']['sectors'][0].keys()))
