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
