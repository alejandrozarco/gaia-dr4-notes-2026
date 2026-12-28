# Data files for note 2: Gaia DR4 2834109972144324864

Rows as retrieved on 2026-12-02 (UTC). "Derived" marks tables computed here.

| file | content |
|---|---|
| `01_gaia_dr4_nss_two_body_orbit.csv` | `gaiadr4.nss_two_body_orbit` row (AstroSpectroSB1) |
| `02_gaia_dr4_nss_masses_and_gaia_source_columns.csv` | `gaiadr4.nss_masses` row with a few `gaia_source` columns, including `tentative_parallax_bias` |
| `03_gaia_dr4_gaia_source.csv` | `gaiadr4.gaia_source` row |
| `04_gaia_dr4_ap_xp.csv`, `05_gaia_dr4_ap_rvs.csv` | DR4 astrophysical parameters from XP and RVS spectra |
| `06_gaia_dr4_spurious_signal.csv` | `gaiadr4.spurious_signal` row |
| `07_gaia_dr3_gaia_source_ruwe.csv` | Gaia DR3 RUWE |
| `08_epoch_radial_velocities_used.csv` | the 49 epoch radial velocities used (from `EPOCH_PARAMETERS_RVS_SINGLE`), after removing one outlying transit (derived) |
| `09_mass_from_catalogue_row.txt` | companion mass from the catalogue row, with and without the parallax bias (derived; `scripts/common/mass_from_catalogue_row.py`) |
| `10_radial_velocity_check.txt` | fits of the epoch radial velocities with the DR4 orbit shape fixed and free (derived) |
| `11_inner_pair_check.txt` | flux ratio to the star and a0/a1 expected for a single main-sequence companion and for an inner pair of two dwarfs (derived) |
| `12_exoplanetlab_refit_masses.txt` | masses from the ExoPlanetLab joint fit, and the comparison of one and two companions (derived; the fit itself is not included) |
| `13_gaia_dr4_rvs_two_body_orbit.csv` | `gaiadr4.rvs_two_body_orbit` row, read 2026-12-03 18:27 UTC |
| `gaia_epoch_data/EPOCH_ASTROMETRY_DR4_<id>.xml`, `EPOCH_PARAMETERS_RVS_SINGLE_DR4_<id>.xml` | Gaia DR4 epoch astrometry and epoch RVS parameters (ESA Gaia Archive DataLink), as downloaded |

Credit: Gaia DR4 and DR3, ESA/Gaia/DPAC (Gaia Collaboration 2026, doi:10.57780/esa-da4c46f). These rows remain under their
provider's terms.
