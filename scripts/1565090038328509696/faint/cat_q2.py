import sys, io, requests, pandas as pd
O = sys.argv[1]; tag = sys.argv[2]; ra, de = float(sys.argv[3]), float(sys.argv[4]); rad = 0.11
def tap(url, q, name):
    try:
        r = requests.post(url, data=dict(REQUEST='doQuery', LANG='ADQL', FORMAT='csv', QUERY=q), timeout=600)
        if r.status_code != 200 or r.text.lstrip().startswith('<'):
            print(name, 'ERR', r.status_code, r.text[:400]); return
        d = pd.read_csv(io.StringIO(r.text)); d.to_csv(f'{O}/{tag}_{name}.csv', index=False); print(name, len(d))
    except Exception as e: print(name, 'EXC', e)
which = sys.argv[5].split(',') if len(sys.argv) > 5 else ['ls10', 'unwise', 'catwise', 'ps1', 'sdss', 'ls9']
if 'ls10' in which:
    tap('https://datalab.noirlab.edu/tap/sync', f"SELECT ra, dec, type, brick_primary, maskbits, fitbits, flux_g, flux_r, flux_i, flux_z, flux_ivar_z, flux_w1, flux_w2, flux_ivar_w1, flux_ivar_w2, nobs_z, ref_cat, ref_id, pmra, pmdec, parallax, mjd_min, mjd_max, shape_r FROM ls_dr10.tractor WHERE 't' = q3c_radial_query(ra, dec, {ra}, {de}, {rad})", 'ls10')
if 'ls9' in which:
    tap('https://datalab.noirlab.edu/tap/sync', f"SELECT ra, dec, type, brick_primary, maskbits, flux_g, flux_r, flux_z, flux_ivar_z, flux_w1, flux_w2, nobs_z, ref_cat FROM ls_dr9.tractor WHERE 't' = q3c_radial_query(ra, dec, {ra}, {de}, {rad})", 'ls9')
if 'unwise' in which:
    tap('https://datalab.noirlab.edu/tap/sync', f"SELECT ra, dec, mag_w1_vg, mag_w2_vg, flux_w1, flux_w2, dflux_w1, dflux_w2, flags_unwise_w1, flags_unwise_w2, flags_info_w1, flags_info_w2, nm_w1, nm_w2 FROM unwise_dr1.object WHERE 't' = q3c_radial_query(ra, dec, {ra}, {de}, {rad})", 'unwise')
if 'catwise' in which:
    tap('https://irsa.ipac.caltech.edu/TAP/sync', f"SELECT source_name, ra, dec, w1mpro, w1sigmpro, w2mpro, w2sigmpro, pmra, pmdec, sigpmra, sigpmdec, ab_flags, cc_flags, nb, na, w1snr, w2snr, par_pm, par_sigma FROM catwise_2020 WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra}, {de}, {rad}))=1", 'catwise')
if 'ps1' in which:
    try:
        r = requests.get('https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.csv', params=dict(ra=ra, dec=de, radius=rad, nDetections_gte=1,
             columns='[objID,raMean,decMean,nDetections,gMeanPSFMag,rMeanPSFMag,iMeanPSFMag,zMeanPSFMag,zMeanPSFMagErr,yMeanPSFMag,yMeanPSFMagErr,zMeanKronMag,yMeanKronMag,qualityFlag,objInfoFlag,epochMean,ng,nr,ni,nz,ny]', pagesize=50000), timeout=600)
        d = pd.read_csv(io.StringIO(r.text)); d.to_csv(f'{O}/{tag}_ps1.csv', index=False); print('ps1', len(d))
    except Exception as e: print('ps1 EXC', e)
if 'sdss' in which:
    q = f"SELECT p.objID, p.ra, p.dec, p.type, p.psfMag_i, p.psfMag_z, p.psfMagErr_z, p.flags, p.clean, p.mjd FROM dbo.fGetNearbyObjEq({ra},{de},{rad*60}) n JOIN PhotoPrimary p ON n.objID=p.objID"
    try:
        r = requests.get('https://skyserver.sdss.org/dr17/SkyServerWS/SearchTools/SqlSearch', params=dict(cmd=q, format='csv'), timeout=600)
        t = r.text.splitlines(); t = t[1:] if t and t[0].startswith('#Table') else t
        d = pd.read_csv(io.StringIO('\n'.join(t))); d.to_csv(f'{O}/{tag}_sdss.csv', index=False); print('sdss', len(d))
    except Exception as e: print('sdss EXC', e, r.text[:300])
