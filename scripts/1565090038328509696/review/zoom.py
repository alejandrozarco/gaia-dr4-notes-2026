import numpy as np, warnings
from astropy.io import fits
from astropy.wcs import WCS
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
warnings.simplefilter('ignore')
R='work/review'
tgt=(201.30792,54.99695); alc=(201.30739,54.98783)
fig,axs=plt.subplots(2,4,figsize=(16,8))
for k,(fn,lab) in enumerate([('uhs_J.fits','J'),('uhs_H.fits','H'),('uhs_K.fits','K'),('ls_dr10_z_alcor_150as.fits','LS z')]):
    h=[e for e in fits.open(R+'/dl/img/'+fn) if e.data is not None and e.data.ndim==2][0]
    d=h.data.astype(float); w=WCS(h.header); ps=float(abs(w.proj_plane_pixel_scales()[0].to_value('arcsec')))
    x,y=w.world_to_pixel_values(*tgt); xa,ya=w.world_to_pixel_values(*alc); x,y=int(round(float(x))),int(round(float(y)))
    hw=int(12/ps); sub=d[y-hw:y+hw+1,x-hw:x+hw+1]; sky=np.nanmedian(sub); v=sub-sky; s=1.4826*np.nanmedian(np.abs(v))
    axs[0,k].imshow(np.arcsinh(v/(2*s)),origin='lower',cmap='gray_r',vmin=-2,vmax=8); axs[0,k].set_title(f'{lab}: 24" box on target, asinh(2 MAD)')
    axs[0,k].plot([hw+(xa-x)*0.0],[hw],'r+')
    # profiles: row through target along x and y
    axs[1,k].plot((np.arange(2*hw+1)-hw)*ps, v[hw,:]/v.max(),label='cut along x'); axs[1,k].plot((np.arange(2*hw+1)-hw)*ps, v[:,hw]/v.max(),label='cut along y (toward Alcor)')
    # gaussian-ish FWHM via second moments within 2"
    yy,xx=np.indices(v.shape); rr=np.hypot(xx-hw,yy-hw)*ps; m=rr<2.5; wv=np.clip(v,0,None)*m
    cx=(wv*xx).sum()/wv.sum(); cy=(wv*yy).sum()/wv.sum()
    sxx=(wv*(xx-cx)**2).sum()/wv.sum(); syy=(wv*(yy-cy)**2).sum()/wv.sum()
    axs[1,k].set_title(f'{lab}: 2nd-moment sigma x {np.sqrt(sxx)*ps:.2f}" y {np.sqrt(syy)*ps:.2f}"'); axs[1,k].legend(fontsize=7); axs[1,k].set_xlim(-8,8)
    print(lab, 'pix', ps, 'sigma_x', np.sqrt(sxx)*ps, 'sigma_y', np.sqrt(syy)*ps, 'centroid offset (pix)', cx-hw, cy-hw)
plt.tight_layout(); plt.savefig(R+'/cutouts_target_zoom.png',dpi=90)
