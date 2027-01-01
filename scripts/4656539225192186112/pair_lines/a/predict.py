import sys; sys.path.insert(0,sys.argv[1]); from orbit import *; from astropy.io import fits
print("clock: T0 %.4f offsets %s (min; min/1000d; s) +- %s chi2 %.1f of %d"%(T0,np.round(CK,3),np.round(np.sqrt(np.diag(CKC)),3),CHI,NS))
def kt(P,M=1.46): return 212.9*(M/P)**(1/3)*1.0      # total relative velocity km/s, sin i = 1, circular
print("K_a+K_b: P 3.6856 d %.1f, P 1.8428 d %.1f km/s (M 1.46)"%(kt(3.6856),kt(1.8428)))
ex=[]
for l in open(D+"12_coralie_dace_velocities.csv").read().split()[1:]: ex.append(("CORALIE",float(l.split(',')[0])))
# APOGEE visit: JD-MID 2458506.537 UTC geocentric; BJD_TDB correction below 0.004 d, phase 0.002
ex.append(("APOGEE",2458506.537))
h=fits.open("dl/rvs/rvs_epoch_4656539225192186112.fits")[1].data
for t in sorted(h['obs_time_rv']): ex.append(("RVS",2455197.5+t))
print("inst BJD v_giant v_pair_centre(q .636; .55-.73) c1=phase(1.8428) c2=phase(3.6856) | 3.6856 d: va,vb for 78+78 | 1.8428 d: bright star K 90 / K 60, other K 108")
import csv; w=csv.writer(open("out/predict.csv","w")); w.writerow("inst bjd vgiant vpair phase1 phase2 v3a v3b v1a90 v1b108".split())
for n,t in ex:
    c=cycles(t); f1=c%1; f2=(c/2)%1; g=v1(t); p=vpair(t); s2=np.sin(2*np.pi*f2); s1=np.sin(2*np.pi*f1)
    r=[n,"%.4f"%t]+["%.3f"%x if k in(2,3) else "%.1f"%x for k,x in enumerate((g,p,f1,f2,p+78*s2,p-78*s2,p-90*s1,p+107*s1))]; w.writerow(r); print(*r,"| rel giant 3.69: %.0f %.0f"%(p+78*s2-g,p-78*s2-g))
