import numpy as np, pandas as pd
plx=40.715; DM=5*np.log10(100/plx)
P=[('Gaia DR4','G',19.105,0.002,'2014.6-2020.0','PSF/LSF; unreliable_g_photometry=False; reference band'),
   ('Gaia DR4','BP',20.394,0.23,'','flux_over_error 4.7; strongly contaminated (expected BP~23 for L1)'),
   ('Gaia DR4','RP',17.360,0.030,'','window photometry; ~0.15-0.2 mag too bright vs G (halo/spike), 2 contaminated XP transits'),
   ('Gaia DR3','G',19.137,0.008,'2014.6-2017.4',''),('Gaia DR3','RP',17.528,0.071,'',''),('Gaia DR3','BP',19.721,0.28,'','contaminated'),
   ('PS1 DR2 mean','i',17.581,0.067,'2010-2014','nDet 23 (i/z/y only); halo/N-spike region; i may be biased bright'),
   ('PS1 DR2 mean','z',16.399,0.041,'2010-2014',''),('PS1 DR2 mean','y',15.381,0.020,'2010-2014',''),
   ('Legacy DR9-north (MzLS)','z_AB',16.739,0.005,'2016-2018','rchisq 956, maskbits 2830 (bright-star/halo); differs from PS1 z by 0.34'),
   ('Legacy DR9-north (BASS)','g_AB',19.998,0.05,'','junk: rchisq 4327, on Alcor spike'),('Legacy DR9-north (BASS)','r_AB',19.065,0.05,'','junk: rchisq 3129'),
   ('UHS DR3 (MKO)','J',14.033,0.004,'2015.05','aperMag3, ppErrBits 16 (deblended), jClass=1'),
   ('UHS DR3 (MKO)','H',13.380,0.003,'2023.37','detection-level aperMag3, ppErrBits 16'),
   ('UHS DR3 (MKO)','K',12.733,0.003,'2019.45','aperMag3, ppErrBits 16'),
   ('unWISE (Schlafly+19)','W1',22.5-2.5*np.log10(9670.2),0.005,'2010-2016','fracflux 0.13: 87% of PSF flux from neighbours (Alcor) -> unreliable'),
   ('unWISE (Schlafly+19)','W2',22.5-2.5*np.log10(14700),0.007,'','fracflux 0.17 -> unreliable'),
   ('2MASS','JHK',np.nan,np.nan,'1999','no PSC source within 15 arcsec (Alcor halo; J~14 should have been detectable)'),
   ('CatWISE2020','W1W2',np.nan,np.nan,'','no source within 60 arcsec (absent)'),
   ('AllWISE','W1W2',np.nan,np.nan,'','nearest 4.0 arcsec, ccf ddHd halo/spike artefact, not this object'),
   ('SDSS DR17','ugriz',np.nan,np.nan,'2002.35','mode 4, garbage psf mags (i=24.3, z=18.4), raErr 1.6 arcsec')]
d=pd.DataFrame(P,columns=['source','band','mag','err','epoch','note']); d['absmag']=d.mag-DM
d.to_csv('data/photometry_compiled.csv',index=False)
pd.set_option('display.width',250); pd.set_option('display.max_colwidth',100); print(d.round(3).to_string()); print('DM',round(DM,3))
# Flux excess (Riello+2021)
G,fbp,frp,fg=19.105,94.422,924.369,404.890
C=(fbp+frp)/fg
for x in [3.034,4.5]:
    C0 = 1.154360+0.033772*x+0.032277*x**2 if x<4 else 1.162004+0.011464*x+0.049255*x**2-0.005879*x**3
    sig=0.0059898+8.817481e-12*G**7.618399
    print(f'C={C:.3f}  for BP-RP={x}: C0={C0:.3f} C*={C-C0:.3f} sigma_C*={sig:.3f} -> {(C-C0)/sig:.1f} sigma')
J,H,Ks=14.033,13.380,12.733
print('colours: G-RP %.3f  G-J %.3f  J-H %.3f H-K %.3f J-K %.3f  i-z %.2f z-y %.2f  y-J %.2f'%(G-17.360,G-J,J-H,H-Ks,J-Ks,17.581-16.399,16.399-15.381,15.381-J))
print('abs: M_G %.2f M_J %.2f M_H %.2f M_K %.2f'%(G-DM,J-DM,H-DM,Ks-DM))
for bcj,bck in [(1.9,3.2),(2.0,3.3)]:
    print('Mbol via BC_J=%.1f: %.2f logL=%.2f ; via BC_K=%.1f: %.2f logL=%.2f'%(bcj,J-DM+bcj,(4.74-(J-DM+bcj))/2.5,bck,Ks-DM+bck,(4.74-(Ks-DM+bck))/2.5))
