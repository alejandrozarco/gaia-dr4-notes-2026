# Scripts for note 3: Gaia DR4 6383229053001389312

Included as run, with local folder names replaced by `work/`, the archive login helper replaced by a plain `requests` session,
and the run label shortened.

| file | content |
|---|---|
| `tap.py`, `fetch_probe.py`, `fetch_epochs.py` | Gaia Archive queries and the download of the epoch data |
| `dr4_mass_mc.py` | companion mass from the catalogue rows (data file 13) |
| `primary_mass.py` | mass of the star and the a0 expected for other companions (data file 14) |
| `rv_check.py` | fits of the epoch radial velocities (data files 11 and 15) |
| `refit_mass.py` | masses from an ExoPlanetLab posterior file (data file 16); the posterior file is not included |
| `exoplanetlab_run_638322_N1s2.toml` | ExoPlanetLab v1.0.0 configuration of the one-companion fit |
| `mast_list.py`, `mast_get.py`, `tess_fold.py`, `tess_rot.py` | TESS light curves from MAST and the fold on the DR4 ephemeris (data file 18) |
| `known_check.py`, `known_check2.py`, `vizier_all.py` | SIMBAD, NASA Exoplanet Archive and VizieR look-ups |
| `../common/mass_from_catalogue_row.py` | companion mass from the catalogue rows (data file 12); re-run from this folder on 2026-12-03 |

Not re-run from this folder: everything except `mass_from_catalogue_row.py`.
