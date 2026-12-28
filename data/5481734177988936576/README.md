# Data files for note 11: Gaia DR4 5481734177988936576 (TOI-4505, TIC 150299840)

Gaia rows as retrieved from the ESA Gaia Archive without a login (synchronous TAP queries by `source_id`, 2026-12-08 UTC).
TESS light curves: SPOC 120-s and 200-s products and full-frame-image light curves from MAST (not redistributed here).
Ground-based light curves: ASTEP photometry files on ExoFOP (not redistributed here). "Derived" marks tables computed here.

| file | content |
|---|---|
| `01_gaia_dr4_rows.txt` | DR4 rows by `source_id`: `nss_two_body_orbit` (Orbital and OrbitalAlternative), `rvs_two_body_orbit`, `nss_masses`, `gbms_multiples`, `vari_classifier_result` |
| `01a_gaia_dr4_validation_row.txt` | `nss_orbital_alternative_validation_criteria_k1_a0` row |
| `02_t14_per_sector_original.txt` | summary of the fits to the per-sector durations T14: slopes, leave-outs, step against line, and means of T14, b and depth scale per year group; original light curves, free depth scale (derived). The per-sector values of this fit are not stored here (description corrected 2026-12-28) |
| `03_t14_per_sector_prewhitened.txt` | the same after removing 12 pulsation frequencies per sector (derived). Added 2026-12-28: its 2018-19 value (471.9 min) was not reproduced by a later separate fit (about 438 min); file 02 has 445 min |
| `03a_t14_remeasured_2026-12-28.txt` | added 2026-12-28: a later separate measurement of the duration against time from the same TESS light curves by two programs: year means, slopes, the spread of the same measures for made-up transits of constant shape, a/R with the shape left free, and the sha256 and times of the two rule files (derived; compiled by hand from the programs' outputs, not a script output) |
| `04_pulsation_frequencies.txt` | pulsation frequencies and amplitudes per sector (derived) |
| `05_ground_transits.txt` | fits of the ASTEP transits (T14, b, mid-time) and their comparison with the TESS trend (derived) |
| `06_transit_times_prewhitened.txt` | per-transit mid-times of 45 TESS transits, pulsations removed, with b and T14 per sector from the same fit, and the ground mid-times (derived) |
| `07_transit_times_original.txt` | the same on the original light curves (derived) |
| `08_injection_floors.txt` | injection tests: timing and b scatter of injected transits, error floors (derived) |
| `09_timing_models.txt` | timing models (none, light-travel time, DR4 three-body, sinusoids), chi2 and BIC, free-period checks, db/dt map (derived) |
| `10_timing_models_with_floor.txt` | the same with the injection error floor (derived) |
| `11_null_outer_orbits.txt` | the three-body fit with shifted or wrong outer orbits (derived) |
| `12_nbody_step_check.txt` | integration step check (derived) |
| `13_prereg_timing.txt`, `13a_...`, `13b_...` | the pre-registration of the timing and three-body tests and its two addenda, with their times |
| `14_prereg_ground.txt` | the rule for the ground-based check, written before the ExoFOP light curves were opened, with its time |

The derived text files are the scripts' outputs as written. In them, "O-C(lane)" and "lane ephem" mean observed minus the linear
ephemeris of the duration search (`P`, `T0` of its run file); "set T_P", "T_P+G" and "T_O" are the pre-whitened TESS times, the
same with the ground transits, and the original TESS times. The pre-registration files (13, 13a, 13b, 14) are copied unchanged,
with their times; they name the search's internal folders and review steps, which are not part of this record. File 13 calls the
`rvs_two_body_orbit` row "RVS orbit"; only its K1 and systemic velocity are fitted to the spectra (added 2026-12-28).
