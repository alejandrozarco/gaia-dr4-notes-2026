# Scripts for note 7: Gaia DR4 3431656505612377856

Both were run on the files in `data/3431656505612377856/`; their printed output is in data files 08 and 09. They need numpy, scipy, pandas
and astropy. `orbit_refit.py` is the same script as in `scripts/2377953104931858944/`.

| file | content |
|---|---|
| `orbit_refit.py` | refit of the epoch astrometry with one orbit; tests for an acceleration, a second period, scan-angle harmonics and a difference between the two halves of the time span (data file 09) |
| `../common/mass_from_catalogue_row.py` | companion mass from the catalogue row (data file 08) |

Commands, from this folder (`D=../../data/3431656505612377856`):

```
python orbit_refit.py $D/gaia_epoch_data/EPOCH_ASTROMETRY_DR4_3431656505612377856.xml 20 4000 > $D/09_epoch_astrometry_refit.txt
python ../common/mass_from_catalogue_row.py $D/01_gaia_dr4_nss_two_body_orbit.csv 3431656505612377856 Orbital 0.49 0.81 -0.0476 1.4
python ../common/mass_from_catalogue_row.py $D/01_gaia_dr4_nss_two_body_orbit.csv 3431656505612377856 Orbital 0.49 0.81 0.0 1.4
python ../common/mass_from_catalogue_row.py $D/01_gaia_dr4_nss_two_body_orbit.csv 3431656505612377856 Orbital n0.60 0.05 -0.0476 1.4
```

The refit was run on 2026-12-03 (UTC) and the mass script on 2026-12-04. The archive queries and the download of the epoch
data were made with scripts that are not included; the table names are in the data README.
