# Scripts for note 8: TOI-124 = Gaia DR4 4656539225192186112

They need numpy, scipy, pandas and matplotlib.

| file | content |
|---|---|
| `make_figure.py` | the figure and the light-travel-time fit, from data files 01, 02, 05 and 06 (re-run from this folder; prints the fit of data file 07) |
| `trends_and_precession.py` | trends, end-of-eclipse estimates and precession estimate, from data files 05 and 06 (re-run from this folder; writes data file 08) |
| `measure.py`, `tdlib.py` | per-sector eclipse fits (data file 05); need the TESS light curves, not included |
| `lc_checks.py` | per-sector depths, odd/even, phase-0.5 and centroid checks (data file 06); needs the TESS light curves and the ephemeris and per-sector tables of the earlier search, not included |

Commands, from the repository root:

```
python scripts/4656539225192186112/make_figure.py
python scripts/4656539225192186112/trends_and_precession.py
python scripts/4656539225192186112/measure.py 29831208 TOI124.01 1.8428078 2460042.199513 1.449 1950.0 nan 5080.0 - 29831208_TOI124.01_all
```

`measure.py` and `lc_checks.py` were run on 2026-12-04 (UTC) in the working folder (`work/`), with the TESS light curves
saved per sector as `work/data/lc/<tic>_sNNN.npz`; local folder names were replaced by `work/` and lines that served only the
working folder's bookkeeping were removed. `make_figure.py` and `trends_and_precession.py` were re-run from this folder on
2026-12-05 and give the same numbers.
