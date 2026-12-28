# Scripts for note 15: GJ 1001BC = Gaia DR4 4996141155411984128

They need numpy and scipy; `figure.py` also matplotlib, `visibility.py` also astropy. All of them run on the data files of this folder's note
and need no download.

| file | content |
|---|---|
| `fit_orbit.py` | orbit from the positions, alone or with the Gaia transits; all tests of the note but the one with the G magnitudes (data file 16; its code is not included); predictions (data file 08) |
| `rescale_positions.py` | makes the position tables 01 and 03 from the positions as measured (files 11 and 03), the NACO north (file 12) and the S13 pixel scale |
| `published_orbit.py` | the elements printed by the original team in 2007 next to the positions of file 01 |
| `frames_to_bands.py` | averages the per-frame positions (file 14) and compares them with file 11 |
| `visibility.py` | altitude of the pair in a dark sky at Paranal, October 2027 to October 2028 (data file 13) |
| `figure.py` | Figure 1 |

Commands, from the repository root:

```
D=data/4996141155411984128; P=scripts/4996141155411984128
python $P/fit_orbit.py $D/01_positions.csv
python $P/fit_orbit.py $D/01_positions.csv --gaia $D/02_gaia_dr4_transits.csv --r12 $D/03_positions_reductions_1_2.csv --r56 $D/09_positions_reductions_5_6.csv --out $D/08_fit_results.json > $D/08_fit_results.txt
python $P/rescale_positions.py $D
python $P/published_orbit.py $D/01_positions.csv
python $P/frames_to_bands.py $D
python $P/visibility.py $D/08_fit_results.json $D/13_visibility_paranal.csv
python $P/figure.py $D/01_positions.csv $D/02_gaia_dr4_transits.csv figures/4996141155411984128_orbit.png
```

`rescale_positions.py $D` only prints the table; with `--write` it writes files 01 and 03 and leaves the residual columns of file 01 empty, which
`fit_orbit.py --omc` then fills. The full fit takes about ten minutes on one core, the fit from the positions alone about three. All scripts were
run from this folder on 2026-12-26 and give the data files. The last digits may differ with other versions of numpy and scipy.
