# Data files for note 8: TOI-124 = Gaia DR4 4656539225192186112

Gaia rows as retrieved from the ESA Gaia Archive on 2026-12-04 (UTC), without a login. The TESS measurements were made on
2026-12-04 from SPOC 2-min light curves (MAST) and on 2026-12-08 from QLP full-frame light curves (MAST); the light curves are not
included. "Derived" marks tables computed here.

| file | content |
|---|---|
| `01_gaia_dr4_nss_two_body_orbit.csv` | `gaiadr4.nss_two_body_orbit` rows (Orbital, OrbitalAlternative, SB1) |
| `02_gaia_dr4_nss_masses.csv` | `gaiadr4.nss_masses` row (ORBITAL_SB1_M1) |
| `03_gaia_dr4_gaia_source.csv` | `gaiadr4.gaia_source` row |
| `04a_gaia_dr4_rvs_two_body_orbit.csv` | `gaiadr4.rvs_two_body_orbit` row |
| `04b_gaia_dr4_gbms_multiples_group_2045111.csv` | `gaiadr4.gbms_multiples` rows of group 2045111 |
| `04c_gaia_dr4_nss_orbital_alternative_validation_criteria_k1_a0.csv` | `gaiadr4.nss_orbital_alternative_validation_criteria_k1_a0` row |
| `05_tess_per_sector_fits.json` | per-sector eclipse fits (derived; `measure.py`): fixed shape from all sectors (`template`), then per sector the impact parameter `b`, duration `T14` (min) and mid-time offset `tc_offset_min` from the TOI ephemeris (P 1.8428078 d), for PDC and SAP flux |
| `06_tess_per_sector_depths.csv` | per-sector box depth, odd/even depths, depth at phase 0.5 and centroid shifts, PDC and SAP (derived; `lc_checks.py`); depths as fractions |
| `07_light_travel_time_fit.csv` | fit of the mid-time offsets with the light-travel delay from the DR4 SB1 orbit (derived; the same fit is in `make_figure.py`) |
| `08_trends_and_precession.txt` | duration, depth and impact-parameter trends, end-of-eclipse estimates and the precession estimate (its a/R cases are superseded for 3.69 d by the fit quoted in the note; derived; `trends_and_precession.py`) |
| `09_tess_qlp_per_sector_2020_2021.csv` | per-sector eclipse fits of the 2020-2021 sectors 27-31 and 33-39 (derived, 2026-12-08) from QLP 10-min light curves (MAST), same fixed shape as file 05, no depth correction; errors include the factor 1.288 of file 11 (i); mid-time offsets in minutes |
| `10_tess_ffi_cadence_check.csv` | the same fits on full-frame light curves of sectors already in files 05-06: QLP and TESS-SPOC 30-min (sectors 1, 3-13) and TESS-SPOC 200-s (sectors 61-69), next to the 2-min values (derived, 2026-12-08); depths in ppt |
| `11_trends_timing_and_velocity_checks.txt` | trends and timing with all 43 sectors, the depth-scale checks, and the comparison of the APOGEE visit and the CORALIE drift with DPAC's `rvs_two_body_orbit`; TESS pointings and WASP availability (derived, 2026-12-08) |
| `12_coralie_dace_velocities.csv` | the eight CORALIE radial velocities of 2018 (km/s) with CCF width, contrast and bisector span, as exported from DACE on 2026-12-08, next to the prediction of DPAC's `rvs_two_body_orbit`; `used` = 1 for the six points kept in 2026-12-08's fit (derived columns: prediction, O-C, and since 2026-12-31 the velocity measured again from the spectra) |
| `13_pair_line_test.txt` | search for the lines of the two stars of the pair in the CORALIE and APOGEE spectra: rules, results and controls of two programs (derived, 2026-12-31) |
| `14_predicted_pair_velocities_2027.csv` | predicted velocities of the three stars on dates that would test the 3.69-d period (derived, 2026-12-31; errors about 0.6 km/s for the bright star, 2 for the others, 0.0003 in phase; phase 0 is an eclipse; the names a and b may be exchanged; DPAC's other two orbit solutions give 1 to 4 km/s less for the bright star) |

Credit: Gaia DR4, ESA/Gaia/DPAC (Gaia Collaboration 2026, doi:10.57780/esa-da4c46f). TESS data: NASA, via MAST (SPOC, TESS-SPOC and QLP light
curves; QLP: Huang et al. 2020; TESS-SPOC: Caldwell et al. 2020). APOGEE DR17: SDSS. CORALIE velocities and spectra: Euler telescope data, processed and distributed by DACE, University of Geneva, under CC BY 4.0 (DACE data access policy, read 2026-12-08). These rows remain under their providers' terms.
