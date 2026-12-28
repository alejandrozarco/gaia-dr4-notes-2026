# Scripts for note 7: Gaia DR4 3431656505612377856

The scripts in this folder were run on the files in `data/3431656505612377856/`; their printed output is in data files 08 to 11.
They need numpy, scipy, pandas and astropy. `orbit_refit.py` is the same script as in `scripts/2377953104931858944/`. The
folders `dr3_window/`, `dr3_window_check/` and `dr3_window_posthoc/` (added 2026-12-21) hold the test "Consistency with Gaia
DR3 and DR2", its independent check and a check added after the results; see the end of this file.

| file | content |
|---|---|
| `orbit_refit.py` | refit of the epoch astrometry with one orbit; tests for an acceleration, a second period, scan-angle harmonics and a difference between the earlier and later halves of the observations, split at the median date (data file 09) |
| `../common/mass_from_catalogue_row.py` | companion mass from the catalogue row (data file 08) |
| `fold_test.py` | the same refit with parts of the time span left out (each calendar year, each of 5 and of 9 equal parts, each transit) and the companion mass for each (data files 10 and 11; added 2026-12-05) |
| `random_drop.py` | the same refit with six transits chosen at random left out, 200 times, as a comparison for leaving out 2016 (data file 10; added 2026-12-05) |

Commands, from this folder (`D=../../data/3431656505612377856`):

```
python orbit_refit.py $D/gaia_epoch_data/EPOCH_ASTROMETRY_DR4_3431656505612377856.xml 20 4000 > $D/09_epoch_astrometry_refit.txt
python fold_test.py $D/gaia_epoch_data/EPOCH_ASTROMETRY_DR4_3431656505612377856.xml folds     # writes folds_summary.txt, folds_jackknife.txt
python random_drop.py $D/gaia_epoch_data/EPOCH_ASTROMETRY_DR4_3431656505612377856.xml random_drop6.txt 200
python ../common/mass_from_catalogue_row.py $D/01_gaia_dr4_nss_two_body_orbit.csv 3431656505612377856 Orbital 0.49 0.81 -0.0476 1.4
python ../common/mass_from_catalogue_row.py $D/01_gaia_dr4_nss_two_body_orbit.csv 3431656505612377856 Orbital 0.49 0.81 0.0 1.4
python ../common/mass_from_catalogue_row.py $D/01_gaia_dr4_nss_two_body_orbit.csv 3431656505612377856 Orbital n0.60 0.05 -0.0476 1.4
```

The refit was run on 2026-12-03 (UTC), the mass script on 2026-12-04, and the two fold scripts on 2026-12-05 (data file 10 joins
folds_summary.txt and random_drop6.txt; data file 11 is folds_jackknife.txt). The archive queries and the download of the epoch
data were made with scripts that are not included; the table names are in the data README.

## Consistency with Gaia DR3 and DR2 (added 2026-12-21)

`dr3_window/`: the test as it was run on 2026-12-21 under the rule in data file 12 (numpy 1.26, scipy 1.11, pandas 2.1 and
astropy 6.0 were used).

| file | content |
|---|---|
| `epoch.py` | reader of the DR4 epoch file (the same CCD selection as `orbit_refit.py`), CCD and transit tables |
| `sim.py` | catalogue rows, DPAC's correlation vector as a matrix, orbit draws, the single-star fit, the excess-noise proxy, the rule's z and verdict |
| `bare_deep_copy/orbit.py` | photocentre orbit from the Thiele-Innes constants (periastron time counted from J2017.5) and draws without correlations; an unchanged copy of a helper of an earlier search |
| `v_checks.py` | checks of the method before the simulation (`validation.txt`; the script was originally named `validate.py`, see data file 14) |
| `decode_corr.py` | order of the orbital parameters in DPAC's correlation vector (`decode_corr.txt`, `corr_decoded_C7.txt`, `corr_decoded_order.txt`) |
| `main_sim.py` | primary run, independent draws, runs C and D, extra check E9 (`sim_results.txt` and `.json`; data files 18 and 19) |
| `runB.py` | run B: the orbit refitted without 2016 and with all data, with the fit of `fold_test.py` (`runB_results.txt` and `.json`) |
| `loo_visits.py` | the primary run with one visit left out at a time (`loo_visits.txt`) |
| `extra_dr2.py` | extra check E12, DR2 window (`extra_dr2.txt`) |
| `collect.py` | summary table (`summary_numbers.txt`) |

The scripts read from and write to fixed folders next to their own: copy `dr3_window/` to `work/code/`, put data files 01 and
03 and the epoch file in `work/src/`, and data files 16 and 17 in `work/out/` as `dr3_gaia_source_row.csv` and
`dr2_gaia_source_rows.csv`. Then, from `work/`:

```
python code/v_checks.py
python code/decode_corr.py
python code/main_sim.py
python code/runB.py
python code/loo_visits.py
python code/extra_dr2.py
python code/collect.py
```

Run this way from the files of this repository on 2026-12-21, they reproduced every file of data folder 20 that they write,
and data files 18 and 19, byte for byte, as well as the per-draw tables of the original run. The archive queries (the DR3 and
DR2 rows and the column descriptions) and a listing of all transits were made with scripts that are not included; the queries
are logged in `20_dr3_window_test_output/sources.txt`.

`dr3_window_check/`: the independent check, written separately from the test code; pure Python (standard library only).

| file | content |
|---|---|
| `vparse.py` | reader of the epoch file (BINARY2 VOTable) |
| `vdata.py` | CCD and transit tables, the DR3 and DR2 windows |
| `vcore.py` | weighted least squares, Kepler's equation, Thiele-Innes constants, along-scan projection |
| `vcat.py` | catalogue rows and the correlation matrix |
| `vgeom.py` | parallax factors from a low-precision solar ephemeris, scan angles of the nominal scanning law |
| `vconv.py` | tests of the conventions (`vconv.txt`) |
| `vcorr.py` | order of the correlation vector (`vcorr.txt`, `vcorr.json`) |
| `vsim.py` | recomputation of the test and attempts to change its outcome (`vsim.txt`, `vsim.json`) |
| `vaen.py` | excess-noise checks (`vaen.txt`) |
| `vrunc.py` | run C (`vrunc.txt`) |

They read `../data/` and write `../out/` relative to their own folder: copy `dr3_window_check/` to `work2/code/`, put data files
01 and 03 and the epoch file in `work2/data/`, create `work2/out/`, then, from `work2/`:

```
python code/vconv.py > out/vconv.txt
python code/vcorr.py > out/vcorr.txt
python code/vsim.py
python code/vaen.py
python code/vrunc.py
```

The DR3 and DR2 values are written into `vsim.py`. Not included: the script that queried the DR3 and DR2 rows again (its
output is in data folder 21) and the command that wrote `vgeom_check.txt` (the functions are in `vgeom.py`). The last line of
`vaen.txt` was added by a separate command; the same fit is in `20_dr3_window_test_output/sim_results.txt` (E9). Run this way
from the files of this repository on 2026-12-21, the scripts reproduced the files of data folder 21 that they write, byte for
byte, except for that line.

`dr3_window_posthoc/swap.py`: a check added after the results had been seen, not in the rule, written by a reviewing run on
2026-12-21. It takes the folder of the independent check's code as its argument and uses its modules and its orbit draws (400,
seed 4242), with the samplings that keep DR3's counts by exchanging one single-transit visit for one of the two transits that
are empty in DR4. After the steps above, with `dr3_window_posthoc/` copied next to `work2/`, from `work2/`:

```
python ../dr3_window_posthoc/swap.py code > out/swap_output.txt
```

The output is data file 22. Run this way from the files of this repository on 2026-12-21, it reproduced data file 22 byte for
byte.
