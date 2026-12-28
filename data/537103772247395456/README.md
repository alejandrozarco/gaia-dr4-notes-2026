# Data files for note 14: TIC 407212972 = Gaia DR4 537103772247395456

Rows as retrieved on 2026-12-25 (UTC). "Derived" marks tables computed here. BTJD is BJD (TDB) - 2457000.

| file | content |
|---|---|
| `01_gaia_dr4_nss_two_body_orbit.csv` | `gaiadr4.nss_two_body_orbit` rows: SB1 and Orbital (columns without a value left out) |
| `01b_gaia_dr4_gaia_source.csv` | selected columns of the `gaiadr4.gaia_source` row |
| `02_gaia_dr4_nss_masses.csv` | `gaiadr4.nss_masses` row; five columns left out, among them `flag`, which is M (DPAC's mass warning) |
| `02b_gaia_dr4_light_frequencies.csv` | the light signal in DPAC's tables: frequencies per day from `spurious_signal` and `vari_classifier_feature` |
| `03_time_shifts.tsv` | time shift of the 0.83-d dips per half sector of TESS, with error and what is left over after the fit (derived) |
| `04_folded_light.tsv` | folded TESS light with the delay taken out, 80 phase bins (derived) |
| `05_delay_fit.json` | results of the fit: mass ratio `q` (giant / pair), errors, chi2, one sector left out, other orbits, masses, light shape (derived) |
| `06_tess_spoc_epochs_and_periods.tsv` | epochs and periods published in the TESS-SPOC data validation files at MAST; `period` is half of the period in the note |
| `07_tess_files_sha256.txt` | the eight TESS light-curve files used, with checksums (not included) |
| `08_earlier_listings.tsv` | what was found about the star in public lists before this note |
| `predictions_2027.tsv` | the 140 dips in TESS sectors 123 and 124, as fixed on 2026-12-25 and not changed since (SHA-256 577c8f4eaddfced22c2d4e9f3834b700a77254b0b3e5e58b3909796ce74e5178) (derived) |

The test with ASAS-SN and Gaia light in the note is not included.
