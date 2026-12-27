# Scripts for note 16: HD 47451 = Gaia DR4 3355773092148236288

They need numpy; `tess_depths.py` also scipy and astropy, `giant_velocities.py` also astropy, `figures.py` also matplotlib. The model is in C and is
compiled into a temporary folder by `three_body.py` (needs `cc`). Only the two scripts with `--fetch` need a download.

| file | content |
|---|---|
| `tess_depths.py` | depth and width of the eclipses in the TESS full-frame images, third reading (`tess_depths_reading3.csv`) |
| `giant_velocities.py` | velocity of the giant from the DR4 epoch spectra without an orbit put in, third reading (`giant_velocities_reading3.csv`) |
| `three_body.c`, `three_body.py` | the model: three bodies integrated in time, light travel time, light of three limb-darkened discs; prints tilt, end and dates |
| `predictions.py` | works out the model columns of the tables again and compares them with the files |
| `figures.py` | the three figures |

Commands, from the repository root (`work` is any folder outside the repository; about 180 MB):

```
D=data/3355773092148236288; P=scripts/3355773092148236288
python $P/tess_depths.py work/tess --fetch
python $P/tess_depths.py work/tess --out work/tess_depths_reading3.csv
python $P/giant_velocities.py work/spectra.fits --fetch
python $P/giant_velocities.py work/spectra.fits --out work/giant_velocities_reading3.csv
python $P/three_body.py $D/model_best_fits.json
python $P/predictions.py $D
python $P/figures.py $D figures
```

Each takes a few seconds, the downloads some minutes. All were run on 2026-12-27 on two computers (macOS and Linux), on the second with all files fetched anew; the two tables of the third reading came out the same.

**Parameters in `model_best_fits.json`.** Star 1 is star_B (hidden in the B eclipses), star 2 is star_A, star 3 the giant. P1, P2: periods of the pair and of the
outer orbit (d) at BTJD 2500; T1, T2: BTJD at which star 2, or the giant, is at the far side; ecosw, esinw: e cos and e sin of the argument of periastron;
i1, i2: inclinations (deg); node1: node of the pair against that of the outer orbit (deg); ln_m12, ln_q, ln_m3: natural logarithms of the mass of the pair, of the ratio
star 2 to star 1 and of the mass of the giant (Msun); ln_R: radii (Rsun); ln_S2, ln_S3: surface brightness against star 1 in the TESS band; k_V: factor on both for V;
u1, u2: limb darkening 1 - u1 (1 - mu) - u2 (1 - mu)^2; du1_V: what is added to u1 for V. Bands between TESS and V lie on a line between them.

Not included: the programs that fitted the model to the light, the random walks behind the 95 per cent ranges, the reading of ASAS, Hipparcos, KELT, MASCARA and STEREO/HI,
the separation of the three spectra, and the first two readings of TESS. Their results are in the data files.
