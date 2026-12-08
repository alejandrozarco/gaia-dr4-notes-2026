# Data files for note 10: Gaia DR4 5870509841674585472 (TIC 208094101)

Rows as retrieved from the ESA Gaia Archive without a login: files 01-08, 10 and 22 on 2026-12-06 (UTC, asynchronous TAP
queries by `source_id`; the values in 01-03 equal the rows saved on 2026-12-04); file 09 on 2026-12-04. The epoch
astrometry was downloaded through DataLink on 2026-12-04. "Derived" marks tables computed here. Files 15-21 come from tests
made on 2026-12-06.

| file | content |
|---|---|
| `01_gaia_dr4_nss_two_body_orbit.csv` | `gaiadr4.nss_two_body_orbit` row (Orbital) |
| `02_gaia_dr4_rvs_two_body_orbit.csv` | `gaiadr4.rvs_two_body_orbit` row (line-integral analysis; P, e, i, T and omega come from a preliminary astrometric solution, per the DR4 documentation) |
| `03_gaia_dr4_nss_masses.csv` | `gaiadr4.nss_masses` row (ORBITAL_LIA_M1) |
| `04_gaia_dr4_gaia_source.csv` | `gaiadr4.gaia_source` row (includes `tentative_parallax_bias`) |
| `05_gaia_dr4_ap_xp.csv` | `gaiadr4.ap_xp` row (GSP-Phot, FLAME, ESP-ELS) |
| `06_gaia_dr4_ap_rvs.csv` | `gaiadr4.ap_rvs` row (GSP-Spec, FLAME from RVS) |
| `07_gaia_dr4_ap_class.csv` | `gaiadr4.ap_class` row |
| `08_gaia_dr4_spurious_signal.csv` | `gaiadr4.spurious_signal` row (periodogram and scan-angle diagnostics) |
| `09_gaia_dr3_sources_within_15arcsec.csv` | Gaia DR3 `gaia_source` columns of the source and its neighbours (`sep` in arcsec from the DR4 position) |
| `10_gaia_dr4_sources_within_60arcsec.csv` | DR4 sources within 60" of the source (`sep` in arcsec); 353 rows including the source |
| `11_gaia_dr4_tables_checked.txt` | which DR4 (and DR3) tables have a row for the source, and how this was checked |
| `12_mass_from_catalogue_row.txt` | companion mass from the catalogue rows (derived; `scripts/common/mass_from_catalogue_row.py` of this repository, run on file 01 with K1 and its error from file 02). Three runs: star mass drawn evenly over DPAC's range 0.848-1.014 Msun with the parallax bias subtracted and without it, and drawn from a normal distribution (0.931, sigma 0.083 Msun) with the bias |
| `13_epoch_astrometry_refit.txt` | refit of the epoch astrometry with one Keplerian orbit and the tests made on it (derived, 2026-12-04; script `orbit_refit.py` of the search, period range given to it 5-4000 d) |
| `14_line_integral_vs_astrometric_amplitude.csv` | K1 of file 02 against the K1 predicted from file 01 for a dark companion; ratio, implied light share `beta` of the companion in G and its error; refit values (derived, 2026-12-04) |
| `15_neighbour_scan_angle_test.csv` | fits of blend-shaped scan-angle terms for the four DR4 neighbours within 5.23", with the orbit removed and not removed (`z` = slope over its error); closest along-scan and across-scan offsets (derived) |
| `16_neighbour_gaia_dr4_vari_summary.csv` | `gaiadr4.vari_summary` rows of the two neighbours that DR4 flags VARIABLE |
| `17_neighbour_mowlavi2021_row.tsv` | VizieR J/A+A/648/A44 (Mowlavi et al. 2021) row of the neighbour 5870509841674586496, as returned by the Harvard mirror |
| `18_gaia_dr4_wd_flagged_orbits_k1a0.csv` | `gaiadr4.nss_orbital_alternative_validation_criteria_k1_a0` rows with `white_dwarf_candidate` = true joined to `nss_two_body_orbit` (period, eccentricity, significance); `m2_dark` in Jupiter masses |
| `19_eccentricity_comparison.txt` | the eccentricity of the source against file 18 (derived) |
| `20_xray_radio_uv_catalogue_lookups.csv` | one line per X-ray, radio, pulsar, UV, gamma-ray and infrared catalogue look-up at the position: radius, status, number of rows. Status `ok-0` with 0 rows for SUMSS and RACS-low even at 30' is treated as a failed query, not a non-detection |
| `21_target_gaia_2mass_wise_photometry.csv` | DR4, 2MASS and AllWISE values of the source used in the infrared colour test (no AllWISE match within the match radius) |
| `22_gaia_dr4_all_source_rvs.csv` | `gaiadr4.all_source_rvs` row (double-lined and emission-line fractions, velocity scatter, scan-angle signal) |
| `gaia_epoch_data/EPOCH_ASTROMETRY_DR4_5870509841674585472.xml` | Gaia DR4 epoch astrometry (ESA Gaia Archive DataLink), as downloaded (saved locally as `table.xml`) |

The infrared colour test compared the source's G-Ks with 3000 DR4 stars of similar XP parameters (Teff 5927-6127 K, log g
4.15-4.35, [M/H] -0.41 to -0.01, E(BP-RP) 0.14-0.24, G 12.3-14.3, 2MASS quality AAA) through a quadratic relation of G-Ks
with BP-RP (robust scatter 0.037 mag); the control sample itself is not included here.

Credit: Gaia DR4 and DR3, ESA/Gaia/DPAC (Gaia Collaboration 2026, doi:10.57780/esa-da4c46f). The line-integral orbits are
described by Bashi, Mazeh et al. (arXiv:2612.02782). 2MASS, AllWISE and the catalogues of file 20 through VizieR (CDS,
Harvard mirror) and HEASARC. These rows remain under their providers' terms.
