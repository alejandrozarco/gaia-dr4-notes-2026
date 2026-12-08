# Data files for note 9: Gaia DR4 4283666073144236032 (HD 173195)

Rows as retrieved from the ESA Gaia Archive without a login: files 01-04, 09-11 and 22 on 2026-12-06 (UTC), the others on
2026-12-03 (UTC). "Derived" marks tables computed here.

| file | content |
|---|---|
| `01_gaia_dr4_nss_two_body_orbit.csv` | `gaiadr4.nss_two_body_orbit` rows (AstroSpectroSB1 and OrbitalAlternative) |
| `02_gaia_dr4_nss_masses.csv` | `gaiadr4.nss_masses` row |
| `03_gaia_dr4_nss_validation_criteria_k1_a0.csv` | `gaiadr4.nss_orbital_alternative_validation_criteria_k1_a0` row (`white_dwarf_candidate`, `p_dark`, third-harmonic fit) |
| `04_gaia_dr4_rvs_two_body_orbit.csv` | `gaiadr4.rvs_two_body_orbit` row (DPAC's line-integral velocity amplitude) |
| `05_gaia_dr4_gaia_source.csv` | `gaiadr4.gaia_source` row |
| `06_gaia_dr4_ap_xp.csv`, `07_gaia_dr4_ap_rvs.csv` | DR4 astrophysical parameters (GSP-Phot, FLAME; GSP-Spec) |
| `08_gaia_dr4_spurious_signal.csv` | `gaiadr4.spurious_signal` row (scan-angle diagnostics) |
| `09_gaia_dr4_vari_rotation_modulation.csv` | `gaiadr4.vari_rotation_modulation` row (no valid rotation period; radial-velocity and cycle periods) |
| `10_gaia_dr4_vari_rad_vel_statistics.csv` | `gaiadr4.vari_rad_vel_statistics` row |
| `11_gaia_dr4_vari_summary.csv` | `gaiadr4.vari_summary` row (photometric and radial-velocity variability statistics) |
| `12_gaia_dr3_gaia_source.csv` | Gaia DR3 `gaia_source` row (two-parameter solution) |
| `13_gaia_dr4_sources_within_60arcsec.csv` | DR4 sources within 60" of the star (`sep` in arcsec), 334 rows including the star |
| `14_epoch_radial_velocities_used.csv` | the 18 epoch radial velocities used (from `EPOCH_PARAMETERS_RVS_SINGLE`; times relative to J2017.5) |
| `15_epoch_radial_velocity_residuals.csv` | residuals of those velocities from the DR4 orbit (derived) |
| `16_mass_from_catalogue_row.txt` | companion mass from the catalogue rows (derived; `scripts/common/mass_from_catalogue_row.py`). Four runs: AstroSpectroSB1 and OrbitalAlternative rows with the star's mass drawn from a normal distribution (0.727, sigma 0.030 Msun) and the parallax bias subtracted; the AstroSpectroSB1 row with the star's mass drawn evenly between 0.69 and 0.76 Msun; the AstroSpectroSB1 row without the bias |
| `17_radial_velocity_check.txt` | fits of the epoch radial velocities (derived; `rv_check.py`) |
| `18_scan_angle_test.txt` | refit of the epoch astrometry: orbit against scan-angle harmonics, period search, binned residuals, two halves (derived; `scan_harm.py`) |
| `19_line_integral_comparison.csv` | DPAC's line-integral K1 against the K1 implied by the astrometric orbit (derived; lane lia_check) |
| `20_self_lensing_geometry.csv` | impact parameter at the two conjunctions (`b_A`, `b_B`, in stellar radii) and the related quantities (derived; lane selflens) |
| `21_hyp_H2_two_m_dwarf_test.txt` | test H2 of lane hyp (2026-12-06): infrared colour against the two-M-dwarf readings; parts not run are stated (derived) |
| `22_dpac_table_lookups.txt` | log of the look-ups of every DR4 derived table for the star (2026-12-06), with the number of rows; tables not listed in the log were looked up on 2026-12-05 during the earlier-record search (all tables with a source-identifier column) |
| `gaia_epoch_data/EPOCH_ASTROMETRY_DR4_4283666073144236032.xml`, `EPOCH_PARAMETERS_RVS_SINGLE_DR4_4283666073144236032.xml` | Gaia DR4 epoch astrometry and epoch RVS parameters (ESA Gaia Archive DataLink, 2026-12-03), as downloaded |

Queries (ADQL, ESA Gaia TAP, anonymous): `SELECT * FROM gaiadr4.<table> WHERE source_id = 4283666073144236032` for each table
in file 22 (for `gbms_multiples`: `source_id1` and `source_id2`; for `nss_resolved_pair`: `source_id` and `source_id_secondary`);
the 60" cone `SELECT source_id, ra, dec, parallax, parallax_error, pmra, pmdec, phot_g_mean_mag, bp_rp, ruwe,
DISTANCE(POINT('ICRS',ra,dec),POINT('ICRS',280.98846,4.65364))*3600 AS sep FROM gaiadr4.gaia_source WHERE
CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',280.98846,4.65364,60/3600))=1` (centre given here to 5 decimals; the run used the
full DR4 position).

Credit: Gaia DR4 and DR3, ESA/Gaia/DPAC (Gaia Collaboration 2026, doi:10.57780/esa-da4c46f); 2MASS (in file 21). These rows
remain under their provider's terms.
