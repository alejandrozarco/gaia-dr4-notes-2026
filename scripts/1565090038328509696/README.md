# Scripts for note 1: Gaia DR4 1565090038328509696

The scripts are included as they were run, in the order the work was done. They are small single-purpose steps, not a
pipeline. Two changes were made for this copy: local folder names were replaced by `work/`, and the helper that opened a
logged-in Gaia Archive session was replaced by a plain `requests` session (the tables used are served without a login;
checked on 2026-12-03 for the `gaia_source` row and the epoch astrometry file of the source, which came back identical).

Re-run from this folder on 2026-12-03, with output identical to the data files:

- `epoch/s6_fit.py` and `epoch/s7_extra.py`, from the files in `data/1565090038328509696/gaia_epoch_astrometry/`
  (data files 16, 17 and 18):
  `python epoch/s6_fit.py <gaia_epoch_astrometry folder> <output folder> <source id> --alcor`, once per source, then
  `python epoch/s7_extra.py <gaia_epoch_astrometry folder> <output folder> 1565090038328509696`.
- `review/kin.py` (data file 06; it writes to `work/review/`).
- `review/params.py` (the relations behind data file 07 and the temperatures and luminosity in the note).
- `review/mass_414.py <folder with the model tables>` (data file 15). The model tables are not included: the Baraffe et
  al. 2015 isochrone file `BHAC15_iso.ukidss` and the ATMO 2020 chemical-equilibrium evolutionary tracks (Phillips et al.
  2020), from their authors' public pages.

Not re-run from this folder: the scripts that query archives or need survey images.

| folder | content |
|---|---|
| `dig/` | first pass: Gaia DR4 and DR3 queries (`a1.py`-`a5.py`, `esa.py`), SIMBAD and VizieR checks (`s1.py`, `s2.py`, `v1.py`, `vc.py`, `vt.py`, `fc.py`), Pan-STARRS1 and UHS rows (`p1.py`, `p2.py`, `wsa.py`, `l1.py`), compiled photometry (`phot.py`), proper motion from ground positions (`pm_indep.py`, `pm_uhs.py`), relative motion (`kin.py`). These expect to be run from a working folder with the scripts in `code/` and the outputs in `data/` |
| `review/` | second pass: published relations (`params.py`, `spt.py`), masses (`mass.py`, `mass_range.py`, `mass_414.py`), relative motion, escape speed and expected numbers of unrelated objects (`kin.py`), UHS image checks of Alcor's light at the source (`get_uhs.py`, `img.py`, `zoom.py`), helpers (`gq.py`, `vz.py`) |
| `epoch/` | Gaia DR4 epoch astrometry: table and column listing (`s1_schema.py`, `s2_cols.py`), choice of comparison sources (`s3_flags.py`), download (`s4_dl.py`), reference rows (`s5_ref.py`), refits (`s6_fit.py`, `s7_extra.py`) |
| `faint/` | search for further co-moving sources in the UHS images around Alcor and Mizar: image and catalogue downloads (`get_img.py`, `wsa.py`, `q_det.py`, `q_det_mizar.py`, `cat_q.py`, `cat_q2.py`, `ls_viewer_cat.py`, `gq.py`), motion search (`motion.py`, `motion3.py`, `owndet.py`, `imastrom.py`), limits (`limits.py`, `masslim.py`, `pairlim.py`), catalogue screens (`catcheck.py`), image stamps (`stamps.py`, `edge_stamps.py`, `wide_view.py`), and the test of the feature 27" from Alcor (`ghost_epoch_test.py`, `ghost_check_v2.py`). The `*_targets.txt` files list the positions passed to `imastrom.py` and `owndet.py` |
| `figures/` | `make_figs.py <work folder>` draws the two figures in `figures/` from the working files |

## Update of 2026-12-08: older images (folder `images/`)

The scripts of the image update (data files 24-28 and the last figure), copied as they were run, with two changes: the path
to data file 06 in `fit_pm.py` now points to a copy in the work folder's `data/`, and three comments that named internal work
folders were shortened. They expect a work folder with the scripts in `code/`, the per-image measurements in `out/`, the
reference tables in `data/` and the downloaded images in `raw/`.

Re-run on 2026-12-08 from a fresh work folder holding these scripts, the files of
`data/1565090038328509696/image_measurements/` (as `out/meas_*.csv` and `data/*_copy.csv`) and data file 06, with output
identical to data files 24-28:
`python code/fit_pm.py` (data files 24, 25 and 26), then `python code/sed_var_plots.py` (data files 27 and 28; it also needs
the Best et al. 2018 L0-L3 selection, `data/best2018_L0L3_north_sel_copy.ecsv`, from VizieR J/ApJS/234/1, not included).

Not re-run from this folder: the steps that query archives or measure images (the images are not redistributed here).

| script | content |
|---|---|
| `dl.py` | download helper (logs URL, size, SHA-256 and time) |
| `q_*.py` | archive queries: 2MASS image lists (IRSA), Pan-STARRS1 file lists and catalogue, SDSS fields and stars, UHS (WSA), MAST footprints |
| `dl_*.py` | image downloads: 2MASS, SDSS frames, Pan-STARRS1 warps and stacks, UHS, unWISE, ZTF |
| `meas.py`, `run_img.py`, `common_drv.py` | measurement code: Gaia DR4 positions propagated to each epoch, astrometric solution on reference stars, the two models of Alcor's light (180-deg rotation; radial model), fit of the source, mirror apertures |
| `drv_2mass15.py`, `drv_2mass.py`, `drv_sdss.py`, `drv_ps1.py`, `drv_uhs.py`, `drv_wise.py`, `drv_misc.py` | per-survey measurement runs, writing `out/meas_*.csv` (DSS and ZTF in `drv_misc.py`) |
| `fit_pm.py` | detection rule, positions per night, proper-motion and parallax fits (data files 24-26) |
| `sed_var_plots.py` | colours against field L0-L3 dwarfs, variability, colour and position plots (data files 27, 28) |
| `figs_seq.py` | the image sequence figure (needs the images) |
| `hdrs.py` | prints FITS headers |

## Corrections of 2026-12-14

Two scripts were changed after an independent review; all other scripts are still as they were run.

- `images/drv_wise.py`: the unWISE zero point used `22.5 - corr`, where `corr` is the median aperture-minus-fit magnitude of
  the reference stars; it is now `22.5 + corr`. The images were not measured again: the `zp` column of
  `data/1565090038328509696/image_measurements/meas_wise.csv` was recomputed from the stored values, and `fit_pm.py` and
  `sed_var_plots.py` were re-run as described above (fresh work folder, same inputs). Data files 24, 27 and 28 change in the W1
  and W2 rows only; data files 25 and 26 are unchanged apart from the last digits of a few floating-point values, which were
  not replaced.
- `figures/make_figs.py`: in panel (d) the shaded luminosity band was half the stated height (-3.78 to -3.68); it now spans
  -3.83 to -3.63. The escape-speed circles in panel (b) now use Alcor's DR4 parallax, as the speeds in `review/relative_motion.csv`
  do (before: the source's parallax after the bias term). The title of panel (b) was shortened (it was cut off), the legend of
  panel (d) no longer calls the tracks of 0.075 Msun and above "stars", and minor tick labels, which newer matplotlib versions
  print on the log axis, are switched off. `figures/1565090038328509696_evidence.png` was redrawn with it from the working
  files of 2026-12-03; the image figure was not changed.
