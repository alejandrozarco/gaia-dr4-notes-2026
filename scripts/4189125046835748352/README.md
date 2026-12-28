# Scripts for note 6: Gaia DR4 4189125046835748352

Both were run on the files in `data/4189125046835748352/`; their printed output is in data files 08, 09 and 10. They need numpy, scipy, pandas
and astropy. `orbit_refit.py` is the same script as in `scripts/2377953104931858944/`.

| file | content |
|---|---|
| `orbit_refit.py` | refit of the epoch astrometry with one orbit; tests for an acceleration, a second period, scan-angle harmonics and a difference between the earlier and later halves of the observations, split at the median date (data file 09) |
| `../common/mass_from_catalogue_row.py` | companion mass from the catalogue row (data files 08 and 10) |

Commands, from this folder (`D=../../data/4189125046835748352`):

```
python orbit_refit.py $D/gaia_epoch_data/EPOCH_ASTROMETRY_DR4_4189125046835748352.xml 5 4000 > $D/09_epoch_astrometry_refit.txt
python ../common/mass_from_catalogue_row.py $D/01_gaia_dr4_nss_two_body_orbit.csv 4189125046835748352 Orbital 0.73 0.84 -0.0520 1.4
python ../common/mass_from_catalogue_row.py $D/01_gaia_dr4_nss_two_body_orbit.csv 4189125046835748352 Orbital 0.73 0.84 0.0 1.4
python ../common/mass_from_catalogue_row.py $D/01_gaia_dr4_nss_two_body_orbit.csv 4189125046835748352 Orbital 0.73 0.84 -0.0520 3.0
python ../common/mass_from_catalogue_row.py $D/01_gaia_dr4_nss_two_body_orbit.csv 4189125046835748352 Orbital n0.70 0.0001 -0.0520 1.4
python ../common/mass_from_catalogue_row.py $D/01_gaia_dr4_nss_two_body_orbit.csv 4189125046835748352 Orbital n0.79 0.0001 -0.0520 1.4
```

The refit was run on 2026-12-03 (UTC) and the mass script on 2026-12-04. The archive queries and the download of the epoch
data were made with scripts that are not included; the table names are in the data README.
