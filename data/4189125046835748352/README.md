# Data files for note 6: Gaia DR4 4189125046835748352

Rows as retrieved from the ESA Gaia Archive on 2026-12-04 (UTC), without a login; the epoch astrometry was downloaded on
2026-12-03. "Derived" marks tables computed here.

| file | content |
|---|---|
| `01_gaia_dr4_nss_two_body_orbit.csv` | `gaiadr4.nss_two_body_orbit` row (Orbital) |
| `02_gaia_dr4_nss_masses.csv` | `gaiadr4.nss_masses` row |
| `03_gaia_dr4_gaia_source.csv` | `gaiadr4.gaia_source` row (includes `tentative_parallax_bias`) |
| `04_gaia_dr4_ap_xp.csv` | DR4 astrophysical parameters from the XP spectra |
| `05_gaia_dr4_spurious_signal.csv` | `gaiadr4.spurious_signal` row (scan-angle diagnostics) |
| `06_gaia_dr3_sources_within_3arcsec.csv` | Gaia DR3 `gaia_source` columns of the star (`sep` in arcsec from the DR4 position) |
| `07_gaia_dr4_sources_within_60arcsec.csv` | DR4 sources within 60" of the star (`sep` in arcsec) |
| `08_mass_from_catalogue_row.txt` | companion mass from the catalogue row (derived; `scripts/common/mass_from_catalogue_row.py`). Three runs with the star's mass drawn evenly between 0.73 and 0.84 Msun: with the parallax bias subtracted, without it, and with the bias and a limit of 3 Msun |
| `09_epoch_astrometry_refit.txt` | refit of the epoch astrometry and the tests made on it (derived; `orbit_refit.py`) |
| `10_mass_with_fixed_star_mass.txt` | companion mass from the catalogue row as in file 08 (bias subtracted), with the star's mass held at 0.70 and at 0.79 Msun (derived, 2026-12-08; `scripts/common/mass_from_catalogue_row.py`, star's mass given as a normal with sigma 0.0001) |
| `gaia_epoch_data/EPOCH_ASTROMETRY_DR4_<id>.xml` | Gaia DR4 epoch astrometry (ESA Gaia Archive DataLink), as downloaded |

Credit: Gaia DR4 and DR3, ESA/Gaia/DPAC (Gaia Collaboration 2026, doi:10.57780/esa-da4c46f). These rows remain under their
provider's terms.
