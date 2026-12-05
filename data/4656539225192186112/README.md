# Data files for note 8: TOI-124 = Gaia DR4 4656539225192186112

Gaia rows as retrieved from the ESA Gaia Archive on 2026-12-04 (UTC), without a login. The TESS measurements were made on
2026-12-04 from SPOC 2-min light curves (MAST), which are not included. "Derived" marks tables computed here.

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
| `08_trends_and_precession.txt` | duration, depth and impact-parameter trends, end-of-eclipse estimates and the precession estimate (derived; `trends_and_precession.py`) |

Credit: Gaia DR4, ESA/Gaia/DPAC (Gaia Collaboration 2026, doi:10.57780/esa-da4c46f). TESS data: NASA, via MAST (SPOC light
curves). These rows remain under their providers' terms.
