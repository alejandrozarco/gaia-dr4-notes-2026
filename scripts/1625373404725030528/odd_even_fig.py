# Figure 2 from data file 10c. Usage: python odd_even_fig.py 10c_odd_even_profile.csv OUT.png
import sys,numpy as np,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
d=np.genfromtxt(sys.argv[1],delimiter=',',names=True); x=d['hours_from_mid_transit']; o,e,so,se=d['odd_ppm'],d['even_ppm'],d['odd_error_ppm'],d['even_error_ppm']
plt.rcParams.update({'font.size':9.5,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#888','xtick.color':'#444','ytick.color':'#444'})
f,(a,b)=plt.subplots(2,1,figsize=(6.6,5.4),sharex=True,gridspec_kw=dict(height_ratios=[2.4,1],hspace=.12))
a.axhline(0,color='#ccc',lw=.8); b.axhline(0,color='#ccc',lw=.8)
a.errorbar(x,o,so,fmt='o-',color='#2a78d6',ms=5,lw=1.4,label='odd transits'); a.errorbar(x,e,se,fmt='s--',color='#eb6834',ms=4.6,lw=1.4,mfc='white',label='even transits'); a.legend(frameon=False,loc='lower left'); a.set_ylabel('Relative flux (ppm)')
b.errorbar(x,o-e,np.hypot(so,se),fmt='o',color='#444',ms=4,lw=1); b.set_ylabel('Odd minus even (ppm)'); b.set_xlabel('Hours from mid-transit (light-travel delay taken out)'); b.set_xlim(-2.55,2.55)
f.align_ylabels(); f.savefig(sys.argv[2],dpi=170,bbox_inches='tight',facecolor='white')
