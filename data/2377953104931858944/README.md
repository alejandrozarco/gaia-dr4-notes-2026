# Data files for note 5: Gaia DR4 2377953104931858944

Rows as retrieved from the ESA Gaia Archive on 2026-12-03 (UTC), without a login. "Derived" marks tables computed here.

| file | content |
|---|---|
| `01_gaia_dr4_nss_two_body_orbit.csv` | `gaiadr4.nss_two_body_orbit` rows (AstroSpectroSB1 and OrbitalAlternative) |
| `02_gaia_dr4_nss_masses.csv` | `gaiadr4.nss_masses` row |
| `03_gaia_dr4_nss_validation_criteria_k1_a0.csv` | `gaiadr4.nss_orbital_alternative_validation_criteria_k1_a0` row |
| `04_gaia_dr4_gaia_source.csv` | `gaiadr4.gaia_source` row |
| `05_gaia_dr4_ap_xp.csv`, `06_gaia_dr4_ap_rvs.csv` | DR4 astrophysical parameters |
| `07_gaia_dr4_spurious_signal.csv` | `gaiadr4.spurious_signal` row (scan-angle diagnostics) |
| `08_gaia_dr4_gbms_row.csv` | `gaiadr4.gbms` row of the star (DPAC's bottom-of-the-main-sequence catalogue), read 19:00 UTC |
| `09_gaia_dr4_vari_rotation_modulation.csv` | `gaiadr4.vari_rotation_modulation` row, read 19:00 UTC |
| `10_gaia_dr4_vari_classifier_result.csv` | `gaiadr4.vari_classifier_result` row |
| `11_gaia_dr3_gaia_source.csv` | Gaia DR3 `gaia_source` row |
| `12_epoch_radial_velocities_used.csv` | the 39 epoch radial velocities used (from `EPOCH_PARAMETERS_RVS_SINGLE`) |
| `13_epoch_radial_velocity_residuals.csv` | residuals of those velocities from the DR4 orbit (derived) |
| `14_mass_from_catalogue_row.txt` | companion mass from the two catalogue rows (derived; `scripts/common/mass_from_catalogue_row.py`). Five runs: both rows with the star's mass drawn from a normal distribution (0.316, sigma 0.015 Msun) and evenly between 0.27 and 0.33 Msun, with the parallax bias subtracted; and the first row without the bias |
| `15_radial_velocity_check.txt` | fits of the epoch radial velocities (derived; `rv_check.py`) |
| `16_epoch_astrometry_refit.txt` | refit of the epoch astrometry and the tests made on it (derived; `orbit_refit.py`) |
| `17_gaia_dr4_sources_within_60arcsec.csv` | DR4 sources within 60" of the star (`sep` in arcsec) |
| `gaia_epoch_data/EPOCH_ASTROMETRY_DR4_<id>.xml`, `EPOCH_PARAMETERS_RVS_SINGLE_DR4_<id>.xml` | Gaia DR4 epoch astrometry and epoch RVS parameters (ESA Gaia Archive DataLink), as downloaded |

Credit: Gaia DR4 and DR3, ESA/Gaia/DPAC (Gaia Collaboration 2026, doi:10.57780/esa-da4c46f). These rows remain under their
provider's terms.
