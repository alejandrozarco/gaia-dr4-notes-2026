# Scripts for note 2: Gaia DR4 2834109972144324864

Included as run, with local folder names replaced by `work/`, the archive login helper replaced by a plain `requests` session,
and the run labels shortened.

| file | content |
|---|---|
| `fetch_epochs.py` | downloads the DR4 epoch astrometry and epoch RVS parameters (DataLink) |
| `rv_check.py` | fits of the epoch radial velocities (data file 10) |
| `inner_pair.py` | flux ratio to the star and a0/a1 for alternative companions (data file 11) |
| `refit_mass.py` | masses from an ExoPlanetLab posterior file (data file 12); the posterior file is not included |
| `exoplanetlab_run_283410_N1.toml`, `..._N2.toml` | ExoPlanetLab v1.0.0 configurations for the one- and two-companion fits |
| `../common/mass_from_catalogue_row.py` | companion mass from the catalogue row (data file 09); re-run from this folder on 2026-12-03 |

Not re-run from this folder: the download, the radial-velocity fits and the ExoPlanetLab fits.
