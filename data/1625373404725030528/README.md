# Data files for note 13: TOI-1131.01 = TIC 198213332 = Gaia DR4 1625373404725030528

Gaia rows as retrieved from the ESA Gaia Archive without a login on 2026-12-14 and 2026-12-15 (UTC; TAP queries by `source_id`);
the per-transit RVS velocities were read from the public Gaia DR4 bulk files on 2026-12-14. "Derived" marks tables computed here,
on 2026-12-13 to 2026-12-15.

| file | content |
|---|---|
| `01_toi1131_sector_offsets_dtt4.csv` | per-sector transit mid-time offsets (min) and errors from the per-sector fit of this note: one transit shape for all sectors, a free mid-time per sector, SPOC 2-min and TESS-SPOC full-frame light curves from MAST; `year` is the sector mean epoch (derived) |
| `02_toi1131_sector_means_esl.csv` | weighted sector means of the ESL per-transit times (K. Pearson, pearsonkyle/Exoplanet-Science-Lab-data, `tess/esl_tess_times.csv`, commit 60eb467) after a linear ephemeris (derived; the ESL rows themselves are not copied) |
| `03_esl_timing_fit.txt` | fit of the ESL per-transit times with the light-travel delay of the DR4 SB1 orbit, per transit and per sector, and the shifted and scaled orbit tests (derived; `esl_fit.py`, `esl_nulls.py`) |
| `04_dr4_nss_two_body_orbit.csv` | `gaiadr4.nss_two_body_orbit` rows (SB1 and OrbitalAlternative; `t_periastron` in days from J2017.5) |
| `04b_dr4_gaia_source.csv` | `gaiadr4.gaia_source` row (position, parallax, proper motion, G, BP-RP, RUWE, radial velocity) |
| `05_dr4_nss_masses.csv` | `gaiadr4.nss_masses` row (ORBITAL_SB1_M1) |
| `06_dr4_rvs_epochs.csv` | Gaia DR4 per-transit RVS velocities of the star (35 rows; `obs_time_rv` in days from J2010.0) |
| `06b_rv_fit.json` | fit of those velocities with DPAC's SB1 elements, free refit, sinusoid at the TOI period and injection tests (derived; `q3_fit.py`) |
| `07_toi1131_timing_fit_summary.csv` | summary of the fit of file 01: s, raw and scaled errors, chi2, shifted-orbit tests, copy calibration (derived) |
| `07b_toi1131_timing_checks.csv` | the same fit with SPOC or TESS-SPOC only, leaving out one year at a time, profiles over the time of periastron and the period, and without the orbit term (derived) |
| `08_controls_toi124_toi1252.csv` | the same per-sector fit and timing model on the control systems TOI-124.01 (note 8) and TOI-1252.01 (derived) |
| `09_earlier_records_same_object.tsv` | records on the same star found by the search for earlier records (source, reference, what each holds) |
