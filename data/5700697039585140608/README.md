# Data files for note 12: Gaia DR4 5700697039585140608 (TIC 11303269)

Rows as retrieved from the ESA Gaia Archive without a login on 2026-12-11 (UTC; TAP queries by `source_id`). The epoch
astrometry was downloaded through DataLink on 2026-12-11. "Derived" marks tables computed here, on 2026-12-11 and 2026-12-12.

| file | content |
|---|---|
| `01_gaia_dr4_nss_two_body_orbit.csv` | `gaiadr4.nss_two_body_orbit` row (Orbital; `t_periastron` in days from J2017.5) |
| `02_gaia_dr4_nss_masses.csv` | `gaiadr4.nss_masses` row (ORBITAL_M1) |
| `03_gaia_dr4_gaia_source.csv` | `gaiadr4.gaia_source` row (includes `tentative_parallax_bias`) |
| `04_gaia_dr4_ap_xp.csv` | `gaiadr4.ap_xp` row (GSP-Phot, FLAME, ESP-ELS) |
| `05_gaia_dr4_spurious_signal.csv` | `gaiadr4.spurious_signal` row (periodogram and scan-angle diagnostics) |
| `06_gaia_dr4_all_source_rvs.csv` | `gaiadr4.all_source_rvs` row (the combined velocity is invalid for this faint star) |
| `07_gaia_dr3_gaia_source.csv` | Gaia DR3 `gaia_source` row (RUWE, excess noise, proper motion used in file 15) |
| `08_gaia_tables_checked.txt` | the DR4 and DR3 tables queried by `source_id` and the number of rows each returned |
| `09_epoch_astrometry_refit.json` | refit of the epoch astrometry with one Keplerian orbit (derived; `scripts/5700697039585140608/epoch_refit.py`): elements, bootstrap errors, chi2 of the single-star, polynomial and orbit models, cross-validation, alternate-transit halves, and chi2 at DR4's P and e with `t_periastron` counted from J2016.0 and from J2017.5 |
| `09b_epoch_refit_period_profile.txt` | best chi2 over e and phase at each trial period (derived) |
| `10_epoch_refit_rule_and_verdict.txt` | the four pass conditions, written before the refit, and the outcome. The wording there ("independent refit supports the DR4 orbit") predates the control runs of file 11; as the note explains, passing these tests shows that the epoch data hold the DR4 orbit and is not independent evidence that the orbit is real |
| `11_refit_controls.txt`, `11b_refit_controls.json` | the same refit on Gaia BH2 and Gaia BH1 (orbits agree with published radial velocities) and on Gaia DR4 2149511735853770112 (DR4 per-transit velocities disagree with its orbit); `unchanged` = `epoch_refit.py` as run on this star, `grid` = `deepB_epoch_refit_grid.py` with a wider period grid (derived). The control epoch files are not included; they can be downloaded from the Gaia archive |
| `12_permutation_null.json`, `12b_permutation_null_trials.csv` | 100 fits after permuting whole-transit residual blocks among transits with the same number of CCD observations (derived; `deepB_perm_null.py`, coarser grid than file 09) |
| `13_companion_mass.json` | companion mass for a dark companion by Monte Carlo over the refit P and a0 and the DR4 parallax, with and without DR4's parallax bias and for several host-mass ranges; quantiles and P(m2 > 1.0, 1.2, 1.4 Msun) (derived) |
| `14_luminous_companion_tests.txt` | fits of the Gaia, 2MASS (or VHS) and AllWISE photometry together with the photocentre orbit for a dark companion (D), one main-sequence companion (S1), an inner pair of main-sequence stars (S2) and an inner white dwarf plus M dwarf (W) (derived; approximate main-sequence relations, not a cited model grid) |
| `15_dr3_minus_dr4_proper_motion.csv`, `15b_dr2_minus_dr4_proper_motion.csv` | DR3 (and DR2) minus DR4 proper motion, observed and as predicted by simulated fits of the DR4 photocentre orbit over each release's time span (random times and scan angles) (derived) |
| `16_xp_blue_excess.csv` | blue-excess and red-shape statistics of the DR4 XP spectrum against 50 stars of similar GSP-Phot parameters (derived) |
| `17_xray_radio_uv_lookups.csv`, `17b_xray_radio_uv_limits.txt` | X-ray, radio, gamma-ray, pulsar and ultraviolet catalogue look-ups at the position and the empirical limits derived from them |
| `18_spectra_lookups.csv` | look-ups for archival spectra and radial velocities (LAMOST, SDSS, RAVE, 6dF, APOGEE, GALAH, Gaia-ESO, SB9, ESO, MAST), with control positions where a service returned no row |
| `19_light_curves.csv`, `19b_light_curve_lookups.txt` | ZTF and DR4 G-band period searches at the orbital period (derived) and the light-curve catalogue look-ups |
| `20_kinematics.txt` | Galactic velocities and orbit parameters over a grid of assumed radial velocities (derived; no radial velocity is known) |
| `21_rv_ephemeris_2027.csv`, `21b_rv_ephemeris_summary.json` | predicted radial-velocity curve for 2027 for a dark companion, both signs (derived) |
| `gaia_epoch_data/EPOCH_ASTROMETRY_DR4_5700697039585140608.xml` | Gaia DR4 epoch astrometry (ESA Gaia Archive DataLink), as downloaded |

Credit: Gaia DR4 and DR3, ESA/Gaia/DPAC (Gaia Collaboration 2026, doi:10.57780/esa-da4c46f). ZTF through IRSA; 2MASS, VHS,
AllWISE and the catalogues of files 17 and 18 through VizieR (Harvard and IDIA mirrors), HEASARC, MAST, the ESO archive, LAMOST
and Data Central. These rows remain under their providers' terms.
