# Scripts for note 12: Gaia DR4 5700697039585140608

They need numpy, scipy, pandas and astropy, and were run on the epoch file in `data/5700697039585140608/gaia_epoch_data/`.

| file | content |
|---|---|
| `epoch_refit.py` | refit of the epoch astrometry with one Keplerian orbit (grid over P 100-8000 d, e and phase, then a local fit); bootstrap by transit, five-fold cross-validation, alternate-transit halves. It contains this star's DR4 elements and jitter (0.097 mas) for the comparison with DR4 (data files 09 and 10) |
| `deepB_epoch_refit_grid.py` | the same with the jitter and DR4 elements given on the command line and a wider period grid (5-8000 d); used for the controls with short periods (data file 11) |
| `deepB_perm_null.py` | permutation test (data file 12) |

Commands, from this folder (`X=../../data/5700697039585140608/gaia_epoch_data/EPOCH_ASTROMETRY_DR4_5700697039585140608.xml`):

```
python epoch_refit.py $X out 5700697039585140608
python deepB_perm_null.py $X out_perm 100
```

The refit was run on 2026-12-11 and the permutation test and controls on 2026-12-12 (UTC). The archive queries, the
downloads, the mass, photometry, kinematics and ephemeris calculations and the figures were made with scripts that are not
included; their outputs are in the data files.
