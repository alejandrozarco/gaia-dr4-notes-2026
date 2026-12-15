# Scripts for note 13: TOI-1131.01 = Gaia DR4 1625373404725030528

They need numpy, scipy, pandas and matplotlib.

| file | content |
|---|---|
| `esl_fit.py` | fit of per-transit mid-times with a linear ephemeris plus s times the light-travel delay of the DR4 SB1 orbit; per transit and per sector; shifted-orbit tests (data file 03) |
| `esl_nulls.py` | chi2 of the same fit for the DR4 orbit and for shifted and scaled orbits, and profiles over the time of periastron and the period (data file 03) |
| `q3_fit.py` | fit of the DR4 per-transit RVS velocities with DPAC's SB1 elements, sinusoid at the TOI period, injection tests (data file 06b) |
| `fig.py` | Figure 1 from data files 01, 02, 04 and 05 |

Commands, from this folder (`D=../../data/1625373404725030528`; `ESL` = `tess/esl_tess_times.csv` of
pearsonkyle/Exoplanet-Science-Lab-data at commit 60eb467):

```
python esl_fit.py $ESL $D/04_dr4_nss_two_body_orbit.csv $D/05_dr4_nss_masses.csv sector_means.csv
python esl_nulls.py $ESL $D/04_dr4_nss_two_body_orbit.csv $D/05_dr4_nss_masses.csv
python q3_fit.py $D/04_dr4_nss_two_body_orbit.csv <folder with rv_epochs.csv = copy of data file 06>
python fig.py $D/01_toi1131_sector_offsets_dtt4.csv $D/02_toi1131_sector_means_esl.csv $D/04_dr4_nss_two_body_orbit.csv $D/05_dr4_nss_masses.csv fig.png
```

The per-sector transit fit that produced data file 01 (light-curve download, transit model, shifted-phase copies) and the timing
model with the copy calibration that produced files 07, 07b and 08 are part of a larger search pipeline and are not included;
their outputs are in the data files. The timing model is the one of note 8.
