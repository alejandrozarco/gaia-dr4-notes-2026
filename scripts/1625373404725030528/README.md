# Scripts for note 13: TOI-1131.01 = Gaia DR4 1625373404725030528

They need numpy, scipy, pandas and matplotlib; the `odd_even_*.py` files also astropy.

| file | content |
|---|---|
| `esl_fit.py` | fit of per-transit mid-times with a linear ephemeris plus s times the light-travel delay of the DR4 SB1 orbit; per transit and per sector; shifted-orbit tests (data file 03) |
| `esl_nulls.py` | chi2 of the same fit for the DR4 orbit and for shifted and scaled orbits, and profiles over the time of periastron and the period (data file 03) |
| `q3_fit.py` | fit of the DR4 per-transit RVS velocities with DPAC's SB1 elements, sinusoid at the TOI period, injection tests (data file 06b) |
| `fig.py` | Figure 1 from data files 01, 02, 04 and 05 |
| `odd_even_first.py` | check 1 of the odd and even depths: mean depth per transit (data file 10) |
| `odd_even_second.py` | check 2, which failed its rule: spline baseline and transit fitted together; third argument = knot spacing in days (data file 10) |
| `odd_even_third.py` | check 3: separate code, three other baselines, 33 control phases; writes data files 10b and 10c. A fourth baseline (Gaussian process, 81 +- 14 ppm), the shuffled labels and the comparison of times and durations were run in the same check and are not included |
| `odd_even_spoc.py` | check 4: the same measure on SPOC's detrended light curve; reads the depths printed in the validation reports (data file 10d) |
| `odd_even_fig.py` | Figure 2 from data file 10c |

Commands, from this folder (`D=../../data/1625373404725030528`; `ESL` = `tess/esl_tess_times.csv` of
pearsonkyle/Exoplanet-Science-Lab-data at commit 60eb467):

```
python esl_fit.py $ESL $D/04_dr4_nss_two_body_orbit.csv $D/05_dr4_nss_masses.csv sector_means.csv
python esl_nulls.py $ESL $D/04_dr4_nss_two_body_orbit.csv $D/05_dr4_nss_masses.csv
python q3_fit.py $D/04_dr4_nss_two_body_orbit.csv <folder with rv_epochs.csv = copy of data file 06>
python odd_even_first.py SPOC_2MIN
python odd_even_second.py SPOC_2MIN FFI [0.5]
python odd_even_third.py SPOC_2MIN FFI OUT
python odd_even_spoc.py DVT_FITS DVR_XML ...
python odd_even_fig.py $D/10c_odd_even_profile.csv fig2.png
python fig.py $D/01_toi1131_sector_offsets_dtt4.csv $D/02_toi1131_sector_means_esl.csv $D/04_dr4_nss_two_body_orbit.csv $D/05_dr4_nss_masses.csv fig.png
```

`SPOC_2MIN` is a folder with the 31 SPOC 2-min light curves of TIC 198213332 (`*_s_lc.fits` files, not the 20-s ones), `FFI` one with
the nine TESS-SPOC light curves of sectors 14, 17, 18, 19, 21, 22, 23, 25 and 26, `DVT_FITS` and `DVR_XML` the validation time series
of sectors 14-86 and the reports, all from MAST.

The per-sector transit fit that produced data file 01 (light-curve download, transit model, shifted-phase copies) and the timing
model with the copy calibration that produced files 07, 07b and 08 are part of a larger search pipeline and are not included;
their outputs are in the data files. The timing model is the one of note 8.
