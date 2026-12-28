# Scripts for note 5: Gaia DR4 2377953104931858944

All three were run from this folder on 2026-12-03 (UTC) on the files in `data/2377953104931858944/`; their printed output
is in data files 14, 15 and 16. They need numpy, scipy, pandas and astropy.

| file | content |
|---|---|
| `rv_check.py` | fits of the epoch radial velocities against the DR4 orbit, and a period search of the velocities alone (data files 12, 13 and 15) |
| `orbit_refit.py` | refit of the epoch astrometry with one orbit; tests for an acceleration, a second period, scan-angle harmonics and a difference between the earlier and later halves of the observations, split at the median date (data file 16) |
| `../common/mass_from_catalogue_row.py` | companion mass from the catalogue rows (data file 14) |

Commands, from this folder (`D=../../data/2377953104931858944`):

```
python rv_check.py $D/01_gaia_dr4_nss_two_body_orbit.csv $D/gaia_epoch_data/EPOCH_PARAMETERS_RVS_SINGLE_DR4_2377953104931858944.xml \
    $D/12_epoch_radial_velocities_used.csv $D/13_epoch_radial_velocity_residuals.csv > $D/15_radial_velocity_check.txt
python orbit_refit.py $D/gaia_epoch_data/EPOCH_ASTROMETRY_DR4_2377953104931858944.xml 1.5 1500 > $D/16_epoch_astrometry_refit.txt
python ../common/mass_from_catalogue_row.py $D/01_gaia_dr4_nss_two_body_orbit.csv 2377953104931858944 AstroSpectroSB1 n0.316 0.015 -0.0602 0.075
```

The mass script was run five times (see the data README); the line above is the first run. The archive queries and the
download of the epoch data were made with scripts that are not included; the table names are in the data README.
