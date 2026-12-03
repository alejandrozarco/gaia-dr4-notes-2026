# Data files for note 3: Gaia DR4 6383229053001389312

Rows as retrieved on 2026-12-03 (UTC). "Derived" marks tables computed here.

| file | content |
|---|---|
| `01_gaia_dr4_nss_two_body_orbit.csv` | `gaiadr4.nss_two_body_orbit` rows (AstroSpectroSB1 and OrbitalAlternative) |
| `02_gaia_dr4_nss_masses.csv` | `gaiadr4.nss_masses` row |
| `03_gaia_dr4_nss_validation_criteria_k1_a0.csv` | `gaiadr4.nss_orbital_alternative_validation_criteria_k1_a0` row |
| `04_gaia_dr4_gaia_source.csv` | `gaiadr4.gaia_source` row |
| `05_gaia_dr4_ap_xp.csv`, `06_gaia_dr4_ap_rvs.csv`, `07_gaia_dr4_ap_class.csv` | DR4 astrophysical parameters and classification |
| `08_gaia_dr3_gaia_source.csv` | Gaia DR3 `gaia_source` row |
| `09_2mass_row.csv` | 2MASS row |
| `10_epoch_radial_velocities_used.csv` | the 43 epoch radial velocities used (from `EPOCH_PARAMETERS_RVS_SINGLE`) |
| `11_epoch_radial_velocity_residuals.csv` | residuals of those velocities from the DR4 orbit (derived) |
| `12_mass_from_catalogue_row.txt` | companion mass from the two catalogue rows (derived; `scripts/common/mass_from_catalogue_row.py`) |
| `13_mass_monte_carlo.txt` | an earlier version of the same calculation (derived; `dr4_mass_mc.py`) |
| `14_star_mass_and_alternatives.txt` | mass of the star, and the a0 expected for heavier, luminous companions (derived) |
| `15_radial_velocity_check.txt` | fits of the epoch radial velocities (derived) |
| `16_exoplanetlab_refit_masses.txt`, `17_exoplanetlab_point_estimates.txt` | numbers from the ExoPlanetLab joint fit (derived; the fit itself is not included) |
| `18_tess_fold.txt` | TESS 2-min light curves folded on the DR4 ephemeris: depth at the predicted times (derived) |
| `19_key_numbers.csv` | the catalogue values next to those of the refit (derived) |
| `20_gaia_dr4_gbms_row.csv` | `gaiadr4.gbms` row of the star (DPAC's bottom-of-the-main-sequence catalogue), read 2026-12-03 16:17 UTC |
| `21_gaia_dr4_vari_classifier_result.csv` | `gaiadr4.vari_classifier_result` row, read 2026-12-03 18:27 UTC |
| `22_earlier_catalogue_rows.tsv` | rows of the star in earlier catalogues, from VizieR (Harvard mirror), read 2026-12-03 18:27 UTC: Kirkpatrick et al. 2024 (J/ApJS/271/55, tables 4 and 9), Whiting et al. 2023 (J/AJ/165/193), Abreu et al. 2025 (J/A+A/704/A150), Kervella et al. 2022 (J/A+A/657/A7, table A3) |
| `gaia_epoch_data/EPOCH_ASTROMETRY_DR4_<id>.xml`, `EPOCH_PARAMETERS_RVS_SINGLE_DR4_<id>.xml` | Gaia DR4 epoch astrometry and epoch RVS parameters (ESA Gaia Archive DataLink), as downloaded |

Credit: Gaia DR4 and DR3, ESA/Gaia/DPAC (Gaia Collaboration 2026, doi:10.57780/esa-da4c46f); 2MASS (Skrutskie et al. 2006);
TESS (NASA; SPOC light curves from MAST, not included); VizieR (CDS, Strasbourg) and the catalogues named above. These rows
remain under their providers' terms.
