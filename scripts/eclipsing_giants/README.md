# Scripts for note 17: eclipses of giants with Gaia DR4 orbits

They need numpy, scipy, pandas and matplotlib; `search_period.py` also needs numba. They read
`../../data/eclipsing_giants/` and nothing else.

| file | content |
|---|---|
| `common.py` | reading the tables, folding, the trapezoid |
| `fit_eclipses.py` | period, mid-eclipse, length, ingress and depths (data file 05), and the test with the last 700 days left out (07c) |
| `search_period.py` | free search near the orbital period, with controls (07) |
| `conjunction.py` | Kepler fits of the velocities: when the visible star is in front (07b) |
| `make_figures.py` | Figures 1 and 2 |

Commands, from this folder:

```
python fit_eclipses.py --holdout > 07c_holdout.txt
python search_period.py > 07_free_search.tsv
python conjunction.py > 07b_velocity_conjunction.tsv
python make_figures.py ../../figures
```

The fit takes about 10 minutes with the option and a few minutes without it, the search about 10 minutes, the others
about a minute, on one core. All were run from this folder on 2026-12-26 and again on 2026-12-27. The fit gives the periods and times of the
main eclipses in data file 05 to the last digit or within a few hundredths of their errors; the errors come from random
draws and change, for TYC 4313-1117-1 by a factor of two. The shallow eclipse of TYC 8331-1279-1 comes out longer and
shallower than in file 05 (see the data README).

Not included: the reduction of the raw light to data files 01 and 02, the script that wrote `predictions_2027.csv`, the
search of the plates with times from ASAS-SN alone, and the models of the temperatures, sizes and masses.
