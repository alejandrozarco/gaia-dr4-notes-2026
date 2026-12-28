# Data files for note 17: eclipses of giants with Gaia DR4 orbits

Eleven stars in one folder, because one method was used for all; the names and Gaia DR4 numbers are in file 05. Rows of
the archives as retrieved from 2026-12-25 to 2026-12-27 (UTC). "Derived" marks tables computed here. Times are BJD (TDB),
except for the Harvard plates, which are not corrected to the barycentre (up to 0.006 d).

| file | content |
|---|---|
| `01_light_eclipses_masked.csv` | light used for Table 1: Harvard plates (DASCH, blue), ASAS-3 V, ASAS-SN V and g; magnitudes relative to a slow baseline (fainter = positive), made with the known eclipses left out; `sigma` is the scatter of the series. ASAS-SN in half-day means, without the points the survey flags worst (quality & 0x617). The rows `TYC 8331-1279-1 shallow` are the same star with the baseline made for the shallow eclipse (derived) |
| `02_light_plain_running_median.csv` | the same light in nightly medians with a plain running median taken out, made without knowledge of the eclipse times; used for the free search (derived) |
| `03_dr4_epoch_velocities.csv` | Gaia DR4 epoch velocities (public files of the archive); for TYC 6539-352-1 the narrow set of the two-line file |
| `04_dr4_orbits.csv` | `gaiadr4.nss_two_body_orbit` rows of the eleven stars |
| `05_results.csv` | period and mid-eclipse with errors, length, ingress and depths without, and the start values of the fit (derived). `eclipses_with_data` counts eclipses with at least one useful point within 1.5 lengths of the middle; those with a point inside the half length are fewer, 40 to 76 per cent of these. The last row, the shallow eclipse of TYC 8331-1279-1, has two shapes that fit about as well: 1.8 d and 0.07 mag here, 2.4 d and 0.055 mag in file 07c; the times agree within the error. The ingress of TYC 6539-352-1, TYC 1315-689-1 and TYC 8319-1664-1 is the lower limit set in the fit (5 per cent of the length), and that of the last row the upper limit (the length itself); these are not measured values |
| `06_tess_sector19_raw_tyc3732.csv` | TYC 3732-223-1, TESS sector 19: raw light (SAP_FLUX of the QLP file) in 2-hour means (derived) |
| `07_free_search.tsv` | free search and 200 controls with shuffled light per star, for all light together and for each survey (derived) |
| `07b_velocity_conjunction.tsv` | Kepler fits of the velocities: time at which the visible star is in front, minus mid-eclipse (derived) |
| `07c_holdout.txt` | the fits repeated by `fit_eclipses.py --holdout`, and the test with the last 700 days left out (derived) |
| `08_earlier_listings.tsv` | what was found about the stars in public lists before this note |
| `predictions_2027.csv` | the 39 eclipses of 2027 and, in the last two rows, the next ones of TYC 1315-689-1 (2029) and TYC 8698-1176-1 (2031), as fixed on 2026-12-25 and not changed since; the remark of these two rows has a comma without quotation marks, so they have 14 fields and not 13 (SHA-256 b8505f31098f5342f8ae8676402f917af643452ab1f20bf0dbd7ee384c7500e1). TYC 7870-63-1 stands there under its number, Gaia DR4 5972257887441924608. `error_d_1sigma` is not measured: it is 5 per cent of the length in all rows but that of TYC 1315-689-1 (derived) |
| `predictions_2027_test.txt` | how that table is to be tested, written on the same day. "The same cuts" in point 1 means the default view of ASAS-SN Sky Patrol, quality & 0x617 left out |

Notes on the numbers. Errors of the mid-eclipse below about 0.05 d in file 05 are formal: another code puts the middle of TYC
2917-1206-1 0.06 d later. The conjunction taken from the orbit rows of file 04, instead of from the velocities, falls 21.5 d
later for TYC 6539-352-1 and 34 d later for TYC 8698-1176-1, still inside the dips, and at most about 3.5 d away for the other
nine within the years of DR4 (it changes from eclipse to eclipse, because the periods differ a little). The UT column of
`predictions_2027.csv` is the BJD less about one minute, without the light time to the Sun (up to 8 minutes).

Not included: the raw downloads, the light of GALEX, Swift and TESS apart from file 06, and the models of the
temperatures, sizes and masses in the note.
