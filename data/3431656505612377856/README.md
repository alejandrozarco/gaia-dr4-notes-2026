# Data files for note 7: Gaia DR4 3431656505612377856

Rows as retrieved from the ESA Gaia Archive on 2026-12-04 (UTC), without a login; the epoch astrometry was downloaded on
2026-12-03. "Derived" marks tables computed here. There is no file 04: `gaiadr4.ap_xp` has no row for this source.
Files 12 to 22 (added 2026-12-21) belong to the test "Consistency with Gaia DR3 and DR2" of the note; the Gaia DR3 and DR2 rows
in them were retrieved on 2026-12-21, without a login. Files 14 and 15 are the reports of the test and of the independent check
as they were written on 2026-12-21; they refer to output files by their original names, which are kept in folders 20 and 21
and given in the table below for files 16 to 19. The stored reports and logs were lightly edited for paths and internal tool
names: local folder names are replaced by `work/` (files 14 and 15, `input_sha256.txt`), and mentions of a local tool that is
not part of this repository were removed (files 14 and 15, `sources.txt`, `input_sha256.txt` and `vquery_log.txt`; the tool
did not change any value). Otherwise the reports are unedited and keep the wording of the working notes (for example
"Internal working result; nothing outward", "the formula quoted in the task", and names of local computers).

| file | content |
|---|---|
| `01_gaia_dr4_nss_two_body_orbit.csv` | `gaiadr4.nss_two_body_orbit` row (Orbital) |
| `02_gaia_dr4_nss_masses.csv` | `gaiadr4.nss_masses` row (limits only; reference mass "WD") |
| `03_gaia_dr4_gaia_source.csv` | `gaiadr4.gaia_source` row (includes `tentative_parallax_bias`) |
| `05_gaia_dr4_spurious_signal.csv` | `gaiadr4.spurious_signal` row (scan-angle diagnostics) |
| `06_gaia_dr3_sources_within_3arcsec.csv` | Gaia DR3 `gaia_source` columns of the source (`sep` in arcsec from the DR4 position; the offset is the proper motion between the two epochs) |
| `07_gaia_dr4_sources_within_60arcsec.csv` | DR4 sources within 60" of the source (`sep` in arcsec) |
| `08_mass_from_catalogue_row.txt` | companion mass from the catalogue row (derived; `scripts/common/mass_from_catalogue_row.py`). Three runs: white-dwarf mass drawn evenly between 0.49 and 0.81 Msun with the parallax bias subtracted and without it, and drawn from a normal distribution (0.60, sigma 0.05 Msun) with the bias |
| `09_epoch_astrometry_refit.txt` | refit of the epoch astrometry and the tests made on it (derived; `orbit_refit.py`) |
| `10_fold_test.txt` | refit with parts of the time span left out, and with six random transits left out 200 times (derived, 2026-12-05; `fold_test.py`, `random_drop.py`) |
| `11_fold_test_jackknife.txt` | refit with one transit left out at a time, 56 lines (derived, 2026-12-05; `fold_test.py`) |
| `12_dr3_window_test_rule.txt` | the decision rule of the test, written on 2026-12-21 before any simulation of the source was run (unchanged, so that its SHA-256 can be checked; `rule.txt` in file 14) |
| `13_dr3_window_test_rule_sha256.txt` | SHA-256 of file 12 and the UTC time at which it was recorded (2026-12-21 13:49:52), kept locally and not timestamped by an outside service. The local path of the rule file in the original line is replaced by the name of file 12, so `shasum -a 256 -c 13_dr3_window_test_rule_sha256.txt` checks it from this folder (the time line is reported as not a checksum line) |
| `14_dr3_window_test_results.md` | report of the test: inputs, checks of the method, sampling, primary result, secondary runs B, C and D, extra checks, deviations from the rule and limits (derived, 2026-12-21; `scripts/3431656505612377856/dr3_window/`) |
| `15_dr3_window_test_independent_check.md` | report of the independent re-implementation of the test, with attempts to change its outcome (derived, 2026-12-21; `scripts/3431656505612377856/dr3_window_check/`) |
| `16_gaia_dr3_gaia_source_row.csv` | `gaiadr3.gaia_source` row of the source, all columns (`dr3_gaia_source_row.csv` in file 14) |
| `17_gaia_dr2_gaia_source_row.csv` | `gaiadr2.gaia_source` row of the DR2 match, which `gaiadr3.dr2_neighbourhood` gives as the same source identifier (`dr2_gaia_source_rows.csv` in file 14) |
| `18_dr3_window_sampling.csv` | the 24 DR4 transits with data in the DR3 window, one row per transit: `tid` transit id, `n_fin` and `n_used` CCD values that are finite and used by DPAC, `jd_obs` and `jd_bary` observation and barycentric time (JD), `th` mean scan angle (deg), `fal` parallax factor, `w` and `w_used` mean abscissa (mas) of the CCD values used, `sw` its error (mas) (derived; `sampling_dr3_window.csv` in file 14) |
| `19_dr2_window_sampling.csv` | the same for the 12 DR4 transits with data in the DR2 window (derived; `sampling_dr2_window.csv` in file 14) |
| `20_dr3_window_test_output/` | the printed output of the test scripts, with their original names: `validation.txt` (checks of the method), `decode_corr.txt`, `corr_decoded_C7.txt` and `corr_decoded_order.txt` (inferred order of the orbital parameters in DPAC's correlation vector), `sim_results.txt` and `.json` (primary run, runs C and D, extra check E9), `runB_results.txt` and `.json` (run B), `loo_visits.txt` (one visit left out), `extra_dr2.txt` (extra check E12), `summary_numbers.txt`, `deviations_log.txt` (interpretations and deviations, written before the results they affect), `sources.txt` (archive queries), `input_sha256.txt` (hashes of the inputs; edited as described above), `dr3_dr2_neighbourhood.csv` (`gaiadr3.dr2_neighbourhood` row) and `dr4_nss_tbo_column_descriptions.csv` (the archive's descriptions of the orbit columns). The per-draw tables (`sim_*_draws.csv`, `runB_*_draws.csv`) are not included; the scripts write them again with the same seeds |
| `21_dr3_window_check_output/` | output of the independent check: `vconv.txt` (conventions), `vcorr.txt` and `.json` (correlation order), `vgeom_check.txt` (parallax factors and scan angles), `vsim.txt` and `.json` (recomputation and attempts to change the outcome, including the DR2 window with the two empty transits), `vaen.txt` (excess noise), `vrunc.txt` (run C), `v_dr3_row.csv` and `v_dr2_row.csv` (the DR3 and DR2 rows, queried again) and `vquery_log.txt` |
| `22_dr3_window_posthoc_swap.txt` | a check added after the results had been seen, not in the rule (written by a reviewing run on 2026-12-21): the primary prediction for the 20 samplings that keep DR3's counts (24 transits, 13 visibility periods) by exchanging one of the five single-transit visits for one of the two transits that are empty in DR4, each at two candidate scan angles from a simple model of the scanning-law geometry; z for the parallax and the two proper-motion components, median excess-noise proxy and verdict for each (derived; `scripts/3431656505612377856/dr3_window_posthoc/swap.py`, output unchanged) |
| `gaia_epoch_data/EPOCH_ASTROMETRY_DR4_<id>.xml` | Gaia DR4 epoch astrometry (ESA Gaia Archive DataLink), as downloaded |

Credit: Gaia DR4, DR3 and DR2, ESA/Gaia/DPAC (Gaia DR4: Gaia Collaboration 2026, doi:10.57780/esa-da4c46f; Gaia DR3: Gaia
Collaboration, Vallenari et al. 2023; Gaia DR2: Gaia Collaboration, Brown et al. 2018). These rows remain under their
provider's terms.
