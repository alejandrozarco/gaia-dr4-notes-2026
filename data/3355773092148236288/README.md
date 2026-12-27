# Data files for note 16: HD 47451 = Gaia DR4 3355773092148236288

Computed here on 2026-12-25 to 2026-12-27 (UTC) with AI-written programs from public data; not peer reviewed. "Tilt 29" and "tilt 150" are the
two ways round of the outer orbit (angle between the two orbits in degrees); both remain possible. Kind A is the eclipse that was the deeper one
in 2018, kind B the other. Lines that start with `#` in a table are comments. Times are BJD (TDB), as seen from the centre of mass of the solar
system; BTJD = BJD - 2457000.

| file | content |
|---|---|
| `depths.csv` | measured depths of the eclipses of the pair by year and survey (table of the note, Figure 1), and the factor that brings them to the TESS band in Figure 1 |
| `tess_depths_reading3.csv` | third reading of the TESS images, one line for each eclipse, with the widths (`tess_depths.py`) |
| `folded_light.csv` | points of Figure 2 |
| `outer_eclipse_light.csv` | points of Figure 3 |
| `outer_eclipses_seen.csv` | drops in the older surveys and in TESS that are consistent with outer eclipses |
| `dr4_velocities.csv` | velocities of the three stars from the 29 epoch RVS spectra of Gaia DR4 |
| `giant_velocities_reading3.csv` | third reading of the velocity of the giant, without an orbit put in (`giant_velocities.py`) |
| `model_best_fits.json` | parameters, tilt, end, masses, radii and chi2 of the fits behind the lines in the figures |
| `model_depth_vs_year.csv` | depth in the models against year, TESS band and V |
| `dates2027_eclipses.csv` | eclipses of the pair, 21 December 2026 to 14 April 2027: times and expected depth, both ways round |
| `dates2027_outer.csv` | outer eclipses of 2027, 2028 and 2029, both ways round |
| `velocities2027.csv` | expected velocities of the three stars near the quarter points of the pair, December 2026 to March 2027 |
| `earlier_records.tsv` | earlier public records of the star that were found, bare rows included |

**The velocities.** Those of the pair in `dr4_velocities.csv` were found by taking the spectra apart with the orbit model as the start, so they
lean on the model, and one code read them. The giant's were read by two such programs that differ by 0.2 km/s (scatter). The third reading does
not take out the lines of the pair and scatters by 1.9 km/s about a sine of 690 d.

## Details of the fits

**Data.** Code 1 has 6387 points: TESS (windows of 0.7 d around the eclipses of the pair, the dip of October 2021 and quiet light of sector 6), ASAS,
Hipparcos, KELT (east and west), MASCARA, STEREO/HI-2A of 2017, 2020 and 2022, Gaia DR4 G light, the DR4 orbit with its correlations, and
the velocities from the DR4 spectra. Code 2 had neither the velocities nor MASCARA, KELT west and STEREO.

**The two ways round.** chi2 of tilt 150 minus chi2 of tilt 29:

| code 1, data | difference |
|---|---|
| all | 129 |
| without three odd eclipse windows of TESS | 119 |
| without sector 71 | 100 |
| without four doubtful ASAS points | 126 |
| without STEREO/HI-2A | 130 |
| without KELT | 105 |
| without KELT and the DR4 orbit | 97 |
| without KELT, the three windows and the four points | 93 |
| without KELT and sector 111 | 107 |
| without velocities, KELT, ASAS and Hipparcos | 64 |
| without the TESS eclipses of the pair | 7 |

| code 2, data | with KELT | without KELT |
|---|---|---|
| all | 77 | 47 |
| without four doubtful ASAS points | 58 | 45 |
| without three odd windows of TESS | 62 | 24 |
| without both | 38 | 25 |
| TESS (with October 2021) and the DR4 orbit only | | 41 |
| TESS eclipses of the pair only, no DR4 orbit | | 6 |

The errors of TESS sectors 6 and 43 were far too large in the first data file of code 1 and were repaired after its first result; before that the
difference for all data was 85. In code 2 deeper minima for tilt 150 were still turning up at the end.

**The end** (last contact of the two discs, year; middle and 95 per cent range of random walks; the single best fit of code 1 for tilt 29 has 2027.62):

| fit | tilt 29 | tilt 150 |
|---|---|---|
| code 1, all data | 2027.59 (2027.54-2027.66) | 2027.22 (2027.17-2027.28) |
| code 2, all data | 2027.63 (2027.57-2027.68) | 2027.24 (2027.20-2027.31) |
| code 2, without four ASAS points | 2027.65 (2027.60-2027.69) | 2027.31 (2027.24-2027.61) |
| code 2, without KELT | 2027.60 (2027.27-2027.67) | 2027.22 (2027.17-2027.27) |

One fit of code 2 without ASAS, but with KELT, ended at 2027.13 for tilt 29, with masses of 0.45, 0.49 and 1.14 Msun. It is not in the ranges; this was decided after the result was seen. No fit of code 2 used the spectra, and stars this light would differ by at most about 100 km/s, where the spectra show about 141. (The lightest fits for tilt 150, with 0.8 and 0.85 Msun, give about 120 km/s and fall short too.) It was also set aside for a second reason, from data that are not used in this note.

**Without a third star.** The same 3090 TESS points, light of the same kind, the pair alone. Three stars (without the DR4 orbit): 2573.9.

| inclination and clock free to drift | chi2 | worse by |
|---|---|---|
| straight clock | 3345 and more | 771 and more |
| smooth clock, up to third order | 2699.6 | 126 |
| smooth clock of fourth order, inclination free in each sector | 2692.1 | 118 |
| clock that also swings like a sine (697 d) | 2606.3 | 32 |
| the same with one more order (705 d) | 2601.1 | 27 |
| inclination fixed, extra light free in each sector | 8358.7 and more | 5785 and more |

The fits with a sine were started from six random periods between 550 and 800 d; other periods were not tried. The limit set beforehand for "fails" was 50. The two fits with a sine stay under it, so the test is not passed as written.

**Tests of the programs.** The light of code 1 and code 2 agrees within 4e-9 for 200 arrangements of the discs. Code 2 was run on four made-up
systems: in three the right way round won, in one the search ended in a wrong solution (true tilt 128 deg, found 53); a scan of the tilt made
afterwards finds the right one there, and finds only the two known solutions in the real data. The range for the end held in all four. The first
best models of code 2 did not match the end of the second dip of October 2021, which they had not seen; those images were then added to the data.
Another program of ours had found tilt 150 worse by several hundred; its fits for that way had started only at outer periods that miss the
right one (688.07 d), so this number is not used. An earlier program, without sector 111, had put the end between July and October 2027 for tilt 29 and between April and October 2027 for tilt 150.

**Limits.** KELT eclipses come out about 17 per cent shallower than the model of code 1; code 2 has no such factor, and its masses are lower with KELT
(1.2, 1.1 and 1.7 Msun) than without (1.4, 1.3 and 1.9). STEREO/HI-2 depths came out too deep for a control star, so only dates are given.
Tides, spots and a fourth body are not in the models.

Credit: Gaia DR4, ESA/Gaia/DPAC (Gaia Collaboration 2026, doi:10.57780/esa-da4c46f). TESS full-frame images: MAST (STScI). The light of ASAS-3,
Hipparcos, KELT, MASCARA and STEREO/HI is the work of the teams named in the note and remains under their terms.
