# Scripts for note 14: TIC 407212972 = Gaia DR4 537103772247395456

They need numpy, scipy, astropy and matplotlib.

| file | content |
|---|---|
| `orbit.py` | DPAC's orbit with its errors, the distance along the line of sight, the masses (used by the others) |
| `fetch.py` | gets the eight TESS light curves from MAST (about 6 MB) |
| `delay.py` | time shift per half sector and the fit against the orbit, with tests (data files 03, 04, 05) |
| `circular.py` | the same shifts with a circle and nothing from Gaia, with a steady clock and with a steady change of period |
| `spoc_times.py` | the same test with the epochs and periods published by TESS-SPOC (data file 06) |
| `predict.py` | the dips in sectors 123 and 124 (`predictions_2027.tsv`) |
| `figure.py` | Figure 1 |

Commands, from this folder (`work` is any folder outside the repository):

```
python fetch.py work/light
mkdir work/out; python delay.py work/light work/out
python circular.py
python spoc_times.py
python predict.py work/predictions_2027.tsv
python figure.py ../../figures/537103772247395456_delay.png
```

`delay.py` takes about 10 seconds, the others less. All but `fetch.py` were run from this folder on 2026-12-26, with the
files that an older copy of `fetch.py` had brought: data files 03 and 04 and the table of predictions came out the same
byte for byte, data file 05 to the last digits.

Not included: the other codes that measured the same delay, and the test with ASAS-SN and Gaia light.
