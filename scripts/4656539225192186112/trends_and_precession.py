"""trends_and_precession.py: eclipse trends and precession estimate for TOI-124 (note 8), from data/4656539225192186112/05 and 06.
(i) trends of eclipse duration and depth over the 31 two-minute TESS sectors and the time when the grazing eclipses would end;
(ii) whether nodal precession driven by the third body on the Gaia DR4 outer orbit can give the measured rate (leading-order formula)."""
import sys, json, math, numpy as np, pandas as pd
import os
DDIR=os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))),'data','4656539225192186112')
rng=np.random.default_rng(124); out=[]
def P(s=''): print(s,flush=True); out.append(s)
J=json.load(open(DDIR+'/05_tess_per_sector_fits.json')); tpl=J['pdc']['template']; k,aR=tpl['k'],tpl['aR']; Pin=J['P']
S=pd.DataFrame(J['pdc']['sectors']); S['T14_e']=(S.T14_hi-S.T14_lo)/2; S['b_e']=(S.b_hi-S.b_lo)/2
L=pd.read_csv(DDIR+'/06_tess_per_sector_depths.csv'); L=L[L.flux=='pdc'][['sector','year','dep','dep_e']]
D=S.merge(L,on='sector',how='left',suffixes=('','_l'))
P('TOI-124 (TIC 29831208). Input: data/4656539225192186112/05_tess_per_sector_fits.json (per-sector template fits, PDC, 2-min, 31 sectors)')
P('and data/4656539225192186112/06_tess_per_sector_depths.csv (per-sector box depths, PDC). Template: k=%.4f, a/R=%.3f (fixed shape from the stacked fit), P=%.7f d.'%(k,aR,Pin))
P('Sectors: %d, %.2f-%.2f; depth rows matched: %d'%(len(D),D.year.min(),D.year.max(),D.dep.notna().sum()))
t0=2022.0; t=D.year.values-t0
def wfit(x,y,e,deg=1):
    W=1/e**2; A=np.vander(x,deg+1); C=np.linalg.inv(A.T@(A*W[:,None])); p=C@(A.T@(W*y)); r=(y-A@p)/e; chi=float(r@r); dof=len(y)-deg-1
    s=max(1.0,chi/dof); return p,C*s,chi,dof
def zero(p,C,n=20000):
    ps=rng.multivariate_normal(p,C,n); z=-ps[:,1]/ps[:,0]+t0; z=z[np.isfinite(z)&(ps[:,0]<0)]
    return np.median(z),np.percentile(z,16),np.percentile(z,84),np.percentile(z,2.5),np.percentile(z,97.5)
P(); P('(i) TRENDS (weighted least squares, errors scaled by sqrt(chi2/dof) when >1; t0=2022.0)')
p,C,chi,dof=wfit(t,D.T14.values,D.T14_e.values); P('  T14 linear: %.2f +- %.2f min/yr, T14(2022.0)=%.1f min, chi2 %.1f/%d'%(p[0],math.sqrt(C[0,0]),p[1],chi,dof))
zl=zero(p,C); P('     -> T14 = 0 (linear extrapolation): %.1f (68%%: %.1f-%.1f; 95%%: %.1f-%.1f)'%zl)
y2=D.T14.values**2; e2=2*D.T14.values*D.T14_e.values
p2,C2,chi2,dof2=wfit(t,y2,e2); P('  T14^2 linear (constant db/dt near the grazing limit): slope %.0f +- %.0f min^2/yr, chi2 %.1f/%d'%(p2[0],math.sqrt(C2[0,0]),chi2,dof2))
z2=zero(p2,C2); P('     -> T14 = 0: %.1f (68%%: %.1f-%.1f; 95%%: %.1f-%.1f)'%z2)
pb,Cb,chib,dofb=wfit(t,D.b.values,D.b_e.values); P('  impact parameter b (template shape): %.4f +- %.4f /yr, b(2022.0)=%.4f, chi2 %.1f/%d'%(pb[0],math.sqrt(Cb[0,0]),pb[1],chib,dofb))
ps=rng.multivariate_normal(pb,Cb,20000); zb=(1+k-ps[:,1])/ps[:,0]+t0; P('     -> b = 1+k = %.4f (last contact): %.1f (68%%: %.1f-%.1f; 95%%: %.1f-%.1f)'%(1+k,np.median(zb),*np.percentile(zb,[16,84,2.5,97.5])))
m=D.dep.notna(); dd=D[m]; dep=dd.dep.values*1e3; dep_e=dd.dep_e.values*1e3
pd1,Cd1,chid,dofd=wfit(dd.year.values-t0,dep,dep_e); P('  depth linear: %.3f +- %.3f ppt/yr, depth(2022.0)=%.2f ppt, chi2 %.1f/%d'%(pd1[0],math.sqrt(Cd1[0,0]),pd1[1],chid,dofd))
zd=zero(pd1,Cd1); P('     -> depth = 0 (linear): %.1f (68%%: %.1f-%.1f; 95%%: %.1f-%.1f)'%zd)
y3=np.clip(dep,1e-3,None)**(2/3); e3=(2/3)*np.clip(dep,1e-3,None)**(-1/3)*dep_e
pd3,Cd3,chid3,dofd3=wfit(dd.year.values-t0,y3,e3); P('  depth^(2/3) linear (overlap area of a grazing eclipse ~ (1+k-b)^1.5): chi2 %.1f/%d'%(chid3,dofd3))
zd3=zero(pd3,Cd3); P('     -> depth = 0: %.1f (68%%: %.1f-%.1f; 95%%: %.1f-%.1f)'%zd3)
for yr in (2018.7,2019.3,2023.4,2025.5):
    sel=np.abs(dd.year.values-yr)<0.5
    if sel.any(): P('  mean depth near %.1f: %.2f ppt (%d sectors)'%(yr,np.average(dep[sel],weights=1/dep_e[sel]**2),sel.sum()))
P(); P('(ii) NODAL PRECESSION BY THE THIRD BODY (leading-order secular formula; e.g. Soderhjelm 1975, as used by Rappaport et al. 2013):')
P('    P_nod = (4/3) (M_tot/m3) (P_out^2/P_in) (1-e_out^2)^(3/2) / cos(i_mut);  max |di/dt| ~ (2 pi / P_nod) sin(i_mut)  (inner orbit normal on a cone of half-angle i_mut)')
Pout,eout,m1,m2=864.24,0.221,0.93,1.46; Min=m2; m3=m1; Mt=Min+m3
P('    DR4: P_out %.2f d, e_out %.3f, i_out 84.4 deg; nss_masses m1 %.2f (bright star = third body), m2 %.2f Msun (= the eclipsing pair, total)'%(Pout,eout,m1,m2))
G_=2.959122e-4  # AU^3 / (Msun d^2)
a_in=(G_*Min*Pin**2/(4*math.pi**2))**(1/3); a_in_R=a_in*215.03
P('    inner pair: a_in = %.4f AU = %.2f Rsun for P_in %.4f d (twice that period: %.2f Rsun)'%(a_in,a_in_R,Pin,a_in_R*2**(2/3)))
Lr=((0.73*0.73/Min)*math.sqrt(a_in))/((Min*m3/Mt)*math.sqrt((G_*Mt*Pout**2/(4*math.pi**2))**(1/3)*math.sqrt(1-eout**2)))
P('    angular-momentum ratio L_in/L_out ~ %.3f (neglected; changes P_nod by <~10%%)'%Lr)
def need_didt(aRx,kx,T14min,dT14dt,Pd):
    # template-shape model: T14 = (P/pi) asin(sqrt((1+k)^2-b^2)/(aR sin i)), b = aR cos i; numerical dT14/di at the current T14
    f=lambda i: (Pd*1440/math.pi)*math.asin(min(1,math.sqrt(max(0,(1+kx)**2-(aRx*math.cos(i))**2))/(aRx*math.sin(i))))
    lo,hi=math.acos(min(1,(1+kx)/aRx)),math.pi/2
    for _ in range(80):
        mid=(lo+hi)/2
        if f(mid)<T14min: lo=mid
        else: hi=mid
    i=(lo+hi)/2; h=1e-6; d=(f(i+h)-f(i-h))/(2*h); return math.degrees(i),abs(dT14dt/d)*180/math.pi, d*math.pi/180
rate=p[0]; T14now=p[1]
P('    measured: dT14/dt = %.2f +- %.2f min/yr at T14 ~ %.0f min (2022.0); b slope (template) %.4f /yr'%(rate,math.sqrt(C[0,0]),T14now,pb[0]))
cases=[('template shape (k %.3f, a/R %.2f), P_in = P'%(k,aR),aR,k,Pin),('template shape, P_in = 2P (if alternate eclipses are primary and secondary)',aR*2**(2/3),k,2*Pin),
       ('physical a/R for 2 x ~0.73 Msun, R ~0.7 Rsun stars, k ~1, P_in = P',a_in_R/0.7,1.0,Pin),('physical a/R, k ~1, P_in = 2P',a_in_R*2**(2/3)/0.7,1.0,2*Pin)]
for lab,aRx,kx,Pd in cases:
    i_in,need,dTdi=need_didt(aRx,kx,T14now,rate,Pd)
    P('  case: %s'%lab)
    P('     inner inclination for T14=%.0f min: %.1f deg; dT14/di = %.1f min/deg; needed |di/dt| = %.3f deg/yr'%(T14now,i_in,dTdi,need))
    row=[]
    for im in (10,20,30,40,45,50,60,70,80):
        Pn=(4/3)*(Mt/m3)*(Pout**2/Pd)*(1-eout**2)**1.5/math.cos(math.radians(im))/365.25
        mx=360/Pn*math.sin(math.radians(im)); row.append('%d:%.0fyr/%.3f'%(im,Pn,mx))
    P('     i_mut: P_nod / max|di/dt| (deg/yr): '+'  '.join(row))
    best=max(360/((4/3)*(Mt/m3)*(Pout**2/Pd)*(1-eout**2)**1.5/math.cos(math.radians(im))/365.25)*math.sin(math.radians(im)) for im in np.arange(1,90,0.5))
    P('     largest max|di/dt| over i_mut: %.3f deg/yr (at i_mut 45) -> measured/largest = %.2f'%(best,need/best))
    if not lab.startswith('template shape (k'):
        pass
P('    minimum mutual inclination from the inclinations alone (template, i_in vs i_out 84.4): |i_out - i_in| (node unknown, so only a lower bound)')
P('done')
open(DDIR+'/08_trends_and_precession.txt','w').write('\n'.join(out)+'\n')
