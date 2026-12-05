# Data files for note 7: Gaia DR4 3431656505612377856

Rows as retrieved from the ESA Gaia Archive on 2026-12-04 (UTC), without a login; the epoch astrometry was downloaded on
2026-12-03. "Derived" marks tables computed here. There is no file 04: `gaiadr4.ap_xp` has no row for this source.

| file | content |
|---|---|
| `01_gaia_dr4_nss_two_body_orbit.csv` | `gaiadr4.nss_two_body_orbit` row (Orbital) |
| `02_gaia_dr4_nss_masses.csv` | `gaiadr4.nss_masses` row (limits only; reference mass "WD") |
| `03_gaia_dr4_gaia_source.csv` | `gaiadr4.gaia_source` row (includes `tentative_parallax_bias`) |
| `05_gaia_dr4_spurious_signal.csv` | `gaiadr4.spurious_signal` row (scan-angle diagnostics) |
| `06_gaia_dr3_sources_within_3arcsec.csv` | Gaia DR3 `gaia_source` columns of the source (`sep` in arcsec from the DR4 position; the offset is the proper motion between the two epochs) |
| `07_gaia_dr4_sources_within_60arcsec.csv` | DR4 sources within 60" of the source (`sep` in arcsec) |
| `08_mass_from_catalogue_row.txt` | companion mass from the catalogue row (derived; `scripts/common/mass_from_catalogue_row.py`). Three runs: white-dwarf mass drawn evenly between 0.49 and 0.81 Msun with the parallax bias subtracted and without it, and drawn from a normal distribution (0.60, sigma 0.05 Msun) with the bias |
| `09_epoch_astrometry_refit.txt` | refit of the epoch astrometry and the tests made on it (derived; `orbit_refit.py`) |
| `10_fold_test.txt` | refit with parts of the time span left out, and with six random transits left out 200 times (derived, 2026-12-05; `fold_test.py`, `random_drop.py`) |
| `11_fold_test_jackknife.txt` | refit with one transit left out at a time, 56 lines (derived, 2026-12-05; `fold_test.py`) |
| `gaia_epoch_data/EPOCH_ASTROMETRY_DR4_<id>.xml` | Gaia DR4 epoch astrometry (ESA Gaia Archive DataLink), as downloaded |

Credit: Gaia DR4 and DR3, ESA/Gaia/DPAC (Gaia Collaboration 2026, doi:10.57780/esa-da4c46f). These rows remain under their
provider's terms.
