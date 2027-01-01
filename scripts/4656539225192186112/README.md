# Scripts for note 8: TOI-124 = Gaia DR4 4656539225192186112

They need numpy, scipy, pandas and matplotlib (`measure_ffi.py` also astropy).

| file | content |
|---|---|
| `make_figure.py` | the figure and the light-travel-time fit, from data files 01, 02, 05 and 06 (re-run from this folder; prints the fit of data file 07) |
| `trends_and_precession.py` | trends, end-of-eclipse estimates and precession estimate, from data files 05 and 06 (re-run from this folder; writes data file 08) |
| `measure.py`, `tdlib.py` | per-sector eclipse fits (data file 05); need the TESS light curves, not included |
| `lc_checks.py` | per-sector depths, odd/even, phase-0.5 and centroid checks (data file 06); needs the TESS light curves and the ephemeris and per-sector tables of the earlier search, not included |
| `measure_ffi.py` | update of 2026-12-08: per-sector eclipse fits on full-frame light curves (QLP 600 s and 1800 s, TESS-SPOC 1800 s and 200 s) with the fixed eclipse shape of data file 05, and the injection test; uses `tdlib.py`; needs the light curves, not included |
| `ffi_tables.py` | update of 2026-12-08: data files 09 and 10 from the fits of `measure_ffi.py`, the error factor f = 1.288, the injection medians and the crowding ratio of data file 11 (i); needs the output of `measure_ffi.py` |
| `trends_and_timing.py` | update of 2026-12-08: trends, cadence check and timing with all 43 sectors, from data files 01, 02, 05, 06, 09 and 10 (data file 11, parts (i) and (ii)); writes `work/trends_and_timing.txt` |
| `velocity_check.py` | update of 2026-12-08: the APOGEE and CORALIE velocities against `rvs_two_body_orbit`, from data files 04a and 12 (data file 11, part (iii), and the derived columns of data file 12); writes `work/velocity_check.txt` |
| `make_figure_2018_2025.py` | update of 2026-12-08: figure 2 (duration and depth per sector, 2018-2025), from data files 05, 06 and 09 |
| `pair_lines/a/`, `pair_lines/b/` | update of 2026-12-31: two programs that look for the lines of the pair in the CORALIE (DACE) and APOGEE spectra (data file 13; figure 3 is `a/fig.py`); need the spectra and the template spectra, not included; copied as they were run, with local folder names replaced by `work/`. `a/` is program A of the note and `b/` program B; `b/testA.py` is the main CORALIE test of B; the eccentric orbits of data file 13 are from an earlier run of `b/testC.py` with `for P in (P1,2*P1)` in place of `for P in ()` |
| `pair_lines/dates/` | update of 2026-12-31: predicted velocities for the dates of data file 14 (`table.py`; reads data file 05, the orbits of data files 01 and 04a are typed in); the last part of `predict.py` needs fit samples that are not included |

Commands, from the repository root:

```
python scripts/4656539225192186112/make_figure.py
python scripts/4656539225192186112/trends_and_precession.py
python scripts/4656539225192186112/measure.py 29831208 TOI124.01 1.8428078 2460042.199513 1.449 1950.0 nan 5080.0 - 29831208_TOI124.01_all

python scripts/4656539225192186112/trends_and_timing.py
python scripts/4656539225192186112/velocity_check.py
python scripts/4656539225192186112/make_figure_2018_2025.py

python scripts/4656539225192186112/measure_ffi.py qlp sap 27,28,29,30,31,33,34,35,36,37,38,39 qlp_sap_600
python scripts/4656539225192186112/measure_ffi.py qlp sap 27,28,29,30,31,33,34,35,36,37,38,39 qlp_sap_600_inj2019 2019
python scripts/4656539225192186112/measure_ffi.py qlp sap 27,28,29,30,31,33,34,35,36,37,38,39 qlp_sap_600_inj2023 2023
python scripts/4656539225192186112/measure_ffi.py qlp sap 1,3,4,5,6,7,8,9,10,11,12,13 qlp_sap_1800
python scripts/4656539225192186112/measure_ffi.py tess-spoc sap 1,3,4,5,6,7,8,9,10,11,12,13 tessspoc_sap_1800
python scripts/4656539225192186112/measure_ffi.py tess-spoc pdc 1,3,4,5,6,7,8,9,10,11,12,13 tessspoc_pdc_1800
python scripts/4656539225192186112/measure_ffi.py tess-spoc sap 61,62,63,64,65,66,67,68,69 tessspoc_sap_200
python scripts/4656539225192186112/measure_ffi.py tess-spoc pdc 61,62,63,64,65,66,67,68,69 tessspoc_pdc_200
python scripts/4656539225192186112/ffi_tables.py
python scripts/4656539225192186112/trends_and_timing.py --fits
```

`measure.py` and `lc_checks.py` were run on 2026-12-04 (UTC) in the working folder (`work/`), with the TESS light curves
saved per sector as `work/data/lc/<tic>_sNNN.npz`; local folder names were replaced by `work/` and lines that served only the
working folder's bookkeeping were removed. `make_figure.py` and `trends_and_precession.py` were re-run from this folder on
2026-12-05 and give the same numbers.

Update of 2026-12-08. The full-frame fits were made on 2026-12-07 and 2026-12-08 (UTC) in the working folder; `measure_ffi.py`
re-run on 2026-12-08 gives the same fits. It reads the QLP and TESS-SPOC light curves as downloaded from MAST into
`work/data/qlp/` and `work/data/tess-spoc/` (not included; another folder can be given in `$FFIDIR`) and writes
`work/data/meas/<tag>.json`; `ffi_tables.py` reads those files and writes data files 09 and 10. `tdlib.py` gained a table
of subsample numbers for the full-frame cadences (200 s: 4, 600 s: 10, 1800 s: 30); the 2-min cadence keeps the earlier rule
(6 subsamples), so `measure.py` gives the same fits as before. Data files 09 and 10 are written by `ffi_tables.py` with one rounding
of the unrounded fits (09: T14 and its error to 0.01 min, depths to 0.001 ppt; 10: all T14 and depth values and errors to
0.001); `trends_and_timing.py` reads them and gives the numbers of data file 11 (i) and (ii); with the option `--fits` it
reads the unrounded fits instead and gives the same numbers (apart from the 200-s PDCSAP depth ratio, 1.005 instead of
1.006, which data file 11 does not quote). The orbit-error ranges
of `velocity_check.py` come from 20000 random draws with a fixed seed.
