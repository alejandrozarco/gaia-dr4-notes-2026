# AI disclosure

AI models produced the content of this repository: the catalogue queries, the analysis scripts, the tables, the figures
and the text. The repository owner chose what to pursue, directed the work and decided on scope and release. The owner
did not check the code or the numbers line by line, and no professional astronomer has reviewed them.

**Models.** Claude models (Anthropic), run through Claude Code, for the queries, the analysis, the figures and this
package. A draft of note 1 was also read by a second AI model (an OpenAI model, run through the Codex CLI); each point it
raised was re-checked before a change was made. Drafts of notes 2 and 4 were read by a separate run of a Claude model that
worked from the data only; no such pass was made on notes 3, 5, 6, 7 and 8. Checks made by AI models are not peer review.

**Corrections made during the work (note 1, Gaia DR4 1565090038328509696).**
- An early draft gave the mass range from the 400-Myr row of the model tables (0.052-0.059 Msun); it was recomputed at
  414 Myr (0.051-0.063 Msun).
- The uncertainty of the luminosity was widened to 0.10 dex to include the scatter of the relations used.
- The projected separation was given as 809 au from the uncorrected parallax; it is 808 au with the bias-corrected one.
- An early draft quoted Alcor's bias-corrected parallax (40.64 mas) as the catalogue value (40.59 mas).
- The residual of Alcor's light in the H band was understated; the note now gives the rms and the largest value per band.
- A statement that 326 catalogues had been examined was replaced by the ten VizieR tables that returned rows.
- A figure label gave the width of the wide image as about 80"; it is 150".
- A statement that a lithium measurement would test mass and age together was reduced to "would constrain".
- In the search for further co-moving sources, the first figure made to test whether an object 27" from Alcor is an
  optical ghost used the stars' 2017.5 positions for every image; the test was repeated with the positions at each image
  epoch (data file 21).
- The wording of the title and text was toned down ("possible" instead of "probable").

**Correction after release (note 1, 2026-12-03).** Versions 0.1 and 0.2 said that no earlier record of the source as a
companion of Alcor had been found. DPAC's own DR4 tables `gbms` and `gbms_multiples` (public since 2026-12-02) list the source
as a candidate Ursa Major member and as a candidate co-moving companion of Alcor. These tables had not been checked; the note
now says so and gives the credit to DPAC.

**Corrections after release (notes 1-4, 2026-12-03, v0.3.1).** Up to v0.3 the "Searched" paragraphs rested on partial
searches. Each note has since been searched again under every known name of its object, in the sources listed in the note,
and the result of every source was recorded before the text was changed. What changed:
- Note 3: the note said that Kirkpatrick et al. 2024 list the star "as single, with a possible-binary flag". They flag it as
  a possible binary from its RUWE and also include it in their table of new 20-pc multiple systems. Two further catalogues
  that had marked the star as a possible binary were not credited: Whiting et al. 2023 and Abreu et al. 2025. All three are
  now under "Earlier records".
- Note 4: DPAC's `gaiadr3.binary_masses` and `gaiadr4.nss_masses` rows, which give a lower limit on the companion mass, and
  the fact that the DR3 orbit is DPAC's, were not mentioned. They are now under "Earlier records".
- Note 2: a further DPAC row for the star (`gaiadr4.rvs_two_body_orbit`) was not mentioned; it is now given.
- Note 1: the statement that only parts of DPAC's paper had been read was replaced by the result of a text search of the
  whole paper. No further earlier record was found.
- All notes: the "Searched" paragraphs now list the names used, the sources, the time of the search and its limits.

**Corrections made during the work (notes 2-4).**
- Note 2: the astrometric companion mass was first given without DR4's tentative parallax bias (1.72 Msun); with it the value
  is 1.49 Msun. One outlying radial-velocity transit that the catalogue flags did not mark was removed, which removed an
  apparent excess scatter (chi2 per degree of freedom 1.79 to 0.62). The level at which an inner pair of two dwarfs is
  disfavoured was first given as 2-3 sigma; it is about 2.4 sigma on the measurement error alone and 1.3 sigma with the
  spread of the prediction.
- Note 3: none recorded. The Mann et al. 2019 relation for the star's mass was applied with coefficients recalled by an AI
  model, not copied from the paper.
- Note 4: an early draft took the companion mass from a fit made here and gave "combined mass above the Chandrasekhar
  limit" as a heading; the mass now comes from the catalogue row, and that heading was dropped. The masses were first given
  without the parallax bias; both versions are now given.

**Note 5 (Gaia DR4 2377953104931858944, added 2026-12-03).** The search for earlier records was completed and recorded
before the note was written. The numbers of the note were produced twice: by one run of a Claude model that selected the
star from the DR4 tables, and again from the archive rows and the epoch data when the note was written; the scripts
in the repository are those of the second pass. Corrections during the work: none recorded. A joint fit with ExoPlanetLab
was started and not finished; it is not used. The refit of the epoch astrometry is a simple least-squares fit made for
this note; its test for scan-angle effects covers only a pattern that is fixed in scan angle.

**Notes 6 and 7 (Gaia DR4 4189125046835748352 and 3431656505612377856, added 2026-12-04).** Both objects were selected from
DR4 `nss_masses` by runs of a Claude model (the selections are described in the notes), which also refitted the epoch
astrometry; when the notes were written the refits were run again from the repository folders and reproduced the stored
output, and the masses were recomputed from the archive rows. The notes were made public at 00:32 UTC with one check of the
search for earlier records still open (the VizieR cone on a second mirror), with the owner's agreement; that check ended at
03:01 and 06:45 UTC, found no catalogue that reports a companion, and the search paragraphs were updated at 07:19 UTC.
Corrections during the work: one phrase in note 6 was toned down ("probably faint" to "would be expected to be faint").

**Note 8 (Gaia DR4 4656539225192186112, TOI-124, added 2026-12-05).** The system was found by runs of a Claude model that
measured transit and eclipse durations in TESS light curves of objects of interest whose host has a Gaia DR4 orbit or
acceleration; further runs measured all 31 two-minute sectors, fitted the eclipse times with the DR4 orbit, estimated the
trends and the precession rate, and searched for earlier records (finished 2026-12-05, 00:12 UTC). When the note was written,
the figure and trend scripts were run again from the repository folder and gave the same numbers, and the DPAC rows and the
arXiv reference were checked against the archive and arXiv. Corrections during the work: an earlier reading of the SIMBAD object
type as "pre-main-sequence" was corrected to "chemically peculiar" (not used in the note); a caveat from an earlier run, that a
1.46-Msun pair giving 8 % of the light is hard to match, was replaced by a rough estimate that two dwarfs of about 0.7 Msun
would give about that ratio.

**Notes 9 and 10 (Gaia DR4 4283666073144236032 = HD 173195 and Gaia DR4 5870509841674585472, added 2026-12-07).** HD 173195
was picked out on 2026-12-03 by runs of a Claude model that looked through the DR4 tables for nearby stars; the source of
note 10 was selected on 2026-12-04 by runs that compared DPAC's line-integral and astrometric orbits of dwarf stars (the
selections are described in the notes). Further runs between 2026-12-03 and 2026-12-07 checked the epoch astrometry, the
epoch radial velocities and the epoch photometry (the last two read from ESA's bulk DR4 files), the neighbours and DPAC's
scan-angle diagnostics, and searched for earlier records. Every number in the two notes was traced to a stored file before
release. Corrections during the work: in the first search for note 10 one SIMBAD look-up used a rounded source identifier
(read through a floating-point number); it was repeated with the exact identifier. In note 10 the light-share limit was
revised from about 0.3 to about 0.2 when the per-transit velocities replaced a summary statistic, and "is explained by the
orbit" was weakened to "can be explained by the orbit". For note 9, the 13.3-d photometric period is reported as not
distinguished from field stars after a comparison with 25 field stars. The search for earlier records repeated before release
(2026-12-07 and 2026-12-08) found that a public GitHub repository had listed the star of note 10 as a candidate on 2026-12-07;
note 10 credits it under "Earlier records".

**Correction after release (notes 6 and 7, 2026-12-04).** The search for earlier records used Zenodo's search, which does
not read the tables inside records. Downloading the files of 23 Zenodo records of DR4 projects later the same day showed
that an independent researcher had listed the star of note 6 as a compact-companion candidate on 2026-12-02 and 2026-12-03, and that
W. Myung's data files of 2026-12-03 listed the source of note 7 as a candidate; note 7 had said that Myung's records concern
other white dwarfs. Both records are now credited under "Earlier records", and the sentence in note 7 is corrected.

**Update after release (note 7, 2026-12-05).** W. Myung's research note on the source (Zenodo, 2026-12-04 17:36 UTC), posted
after note 7, reports that the companion mass depends on the 2016 observations. A Claude model repeated that test with the note's
own refit (scripts fold_test.py and random_drop.py, written for this update); the full-data result reproduces the published
numbers, and the results were checked against the printed output before the paragraph "Dependence on the 2016 data" was added.
Corrections during the work: none recorded.

**Update after release (note 6, 2026-12-06).** The two Zenodo records credited in note 6 were removed from Zenodo on
2026-12-05. Note 6 now says so, keeps the credit and no longer names the records' author; the values it quotes were read
from copies of the records' files downloaded on 2026-12-04. Found while checking every Zenodo record the notes cite (the
other twelve resolve).

**Update after release (notes 6 and 8, 2026-12-08).** Note 8: a Claude model measured the eclipses of the twelve 2020-2021
TESS sectors from QLP full-frame light curves in pre-registered rounds, refit the trends and the timing, and compared the APOGEE
visit and the eight CORALIE velocities on DACE with DPAC's spectroscopic orbit (scripts in `scripts/4656539225192186112/`). The
first round's control failed; a check on 30-min and 200-s light curves then showed a cadence effect, and the depth scale of the
second round was dropped before anything was public. Note 6: DPAC's mass warning (flag M) and FLAME's evolutionary stage are now
stated; the flag's definition is from the DR4 documentation. This was prompted by a later Zenodo preprint (2026-12-08) that
reads the same flag. Corrections during the work: the round-2 depth scale, as above (never public).

**Update after release (note 1, 2026-12-09).** A Claude model measured the public images of the field that it could reach
(DSS, 2MASS, SDSS, Pan-STARRS1, UHS, unWISE, ZTF) after subtracting Alcor's light, with the method and the pass/fail rules
written down before the measurements; it fitted the proper motion without Gaia positions of the source, compared the colours
with field L dwarfs and tested for variability (scripts in `scripts/1565090038328509696/images/`). Its first astrometric
solutions ignored the image distortion and were corrected after the first offsets had been seen; all reported numbers use the
corrected code. A refreshed search for records of the source found J. Gagne's Zenodo list of ultracool-dwarf candidates, made
public about two hours before version 0.1 of note 1; it is now credited in the note.

**Update after release (note 1, 2026-12-14).** The note, its data files and scripts were reviewed independently by an
OpenAI model (GPT-6.3-Astra, run read-only through the Codex command-line tool). A Claude model then re-derived each point
from the files of this repository before changing the note: Gaia transits near Alcor's diffraction spikes are missing for
this source, so the parallax test was narrowed; the image-based proper motion is described as close to DR4 rather than
agreeing with it, with separate fits for 2MASS H and Ks; speeds relative to Alcor are given at one distance; a sign error
in the WISE zero point (`images/drv_wise.py`) was fixed (W1 and W2 change by 0.24 and 0.32 mag; the note does not use them);
the evidence figure was redrawn after errors in two panels; and the time of J. Gagne's list relative to note 1 was
corrected. Points that could not be re-derived from the repository were not added.

**Update after release (note 7, 2026-12-21).** Under the owner's direction, a Claude model tested whether Gaia DR3's
single-star parallax and proper motion of the source are what the DR4 orbit predicts for DR3's own observations. The decision
rule was written down, and its SHA-256 recorded locally, before any simulation of the source was run (data files 12 and 13; the
hash was not timestamped by an outside service); interpretations and deviations were logged before the results they affect
(`deviations_log.txt` in data folder 20), and the checks and arguments added after the results had been seen are labelled as
such in the note. A separate run of a Claude model then wrote its own code for the test, without using the code of the test
run, reproduced the numbers and tried to change the outcome; it had seen the test's results, and it also found that the DR2
comparison lacks two transits that DR2 used, which the test run had not noticed. A reviewing run of a Claude model checked the
draft against the stored files and the search records before release; it added one check after the results (samplings that keep
DR3's counts with one transit exchanged; data file 22, `dr3_window_posthoc/swap.py`), and its findings led to corrections of
the draft's credits and search summary. Before release the scripts of all three runs were run again from the files of this
repository and reproduced the stored outputs (one line that the check had added to an output by a separate command is noted in
the scripts README). Runs of a Claude model searched again for records of the source on 2026-12-21; the later listings found
are credited in the note. Corrections during the work: three entry times in the deviation log were typed later than the real
times and were corrected in the log from the file times; the validation script did not start under its original name (a clash
with a system module) and was renamed before any result came from it. The order of the orbital parameters in DPAC's correlation
vector is not documented in the archive; it was inferred from the data, with acceptance criteria fixed before the inference.

**Note 11 (Gaia DR4 5481734177988936576 = TOI-4505, added 2026-12-09).** TOI-4505.01 was flagged on 2026-12-07 by runs of
a Claude model that searched TESS objects of interest for slow changes of transit duration, with the selection rule and its
threshold written down before the search and calibrated on null copies of the same light curves. Further runs on 2026-12-08
removed the star's pulsations, fitted the ASTEP transits on ExoFOP, measured per-transit times and compared them with a
three-body integration using DPAC's orbit; the timing and three-body tests and two later additions were written down with
their times before their results (data files 13, 13a, 13b; the first addition was written after a preview of 13 of the 100
orbit draws, which the file says). The search for earlier records ran on 2026-12-08 and 2026-12-09. Before release the
scripts were run again from a fresh folder (`scripts/5481734177988936576/README.md`). Corrections during the work: the first
ground-based fit used too coarse a grid of b and read the 2023 ASTEP times with the wrong date offset; one partial 2023
transit that the pre-set rule labelled full was excluded by hand, citing the ExoFOP coverage label (data file 05 includes it in its comparison, the note does not); the first
timing script failed on the ground-based fits and was re-run in full; a printout gave two sinusoid amplitudes in days
(units only). The pre-set rule for the ground-based durations did not foresee that both the TESS trend and a constant duration
could fail through per-transit scatter; taken literally it gives "argues against" the trend, and the run's report (not
included here) keeps that and the reading "not decisive"; the note states both.

**Note 12 (Gaia DR4 5700697039585140608 = TIC 11303269, added 2026-12-12).** The star was picked on 2026-12-11 by runs of a
Claude model that collected DR4 stars listed by others as rows of public tables without a claim, ranked them and tested the
best-ranked ones; the selection was made after seeing the data. Further runs on 2026-12-11 and 2026-12-12 refitted the epoch
astrometry, ran the same refit on three control stars and a permutation test, and made the mass, photometry, kinematics and
ephemeris calculations; each test's pass conditions were written down with their times before the test (data file 10 for the
refit). The search for earlier records ran on 2026-12-11 and 2026-12-12. Corrections during the work: the first inclination
formula in the refit had two terms swapped and was fixed before the refit was run; the pre-stated check against DPAC's mass
assumed no parallax bias, which was wrong (DPAC's value is reproduced only with the bias subtracted); a first reading of "no
GALEX coverage" came from incomplete tables and was corrected; the first search for earlier records did not query the GAMS
catalogue, which lists the star, and the note credits it. The refit's pass conditions were set before the controls were run;
the controls showed that passing them does not test whether the orbit is real, and the note says so.

**Note 13 (TOI-1131.01 = Gaia DR4 1625373404725030528, added 2026-12-15).** The star came from runs of a Claude model on
2026-12-13 that fitted the light-travel delay of DR4 orbits to per-sector TESS transit times of 433 TESS objects of interest; the
test and its pass conditions were written down with their times before the run results were opened. The two control systems
were missing from that search; they were run through the same code on 2026-12-14 and passed. Further runs on 2026-12-14 and
2026-12-15 queried DPAC's tables, fitted the DR4 per-transit velocities, fitted the public ESL per-transit times and searched for
earlier records. Corrections during the work: a first build of the timing table missed 136 run files and was rebuilt before any
fit; a labelling step of the search for earlier records overwrote specific labels and was re-run in the right order; a draft of
the note first argued from DPAC's flux ratio that the companion is a pair, which does not hold for a luminous host, and the
argument was removed.

**Note 14 (TIC 407212972 = Gaia DR4 537103772247395456, added 2026-12-27).** The star came from runs of a Claude model
on 2026-12-25 that looked in the TESS light of giants with heavy DR4 companions for short periods and then tested 11
stars for a delay; this was the one that passed the full rule. None of the three known systems used as controls passed
it there, so the test was built anew for this star, with made-up delays as controls (28 of 30 came back). The delay was
measured by several runs with separate code on the same TESS data; the later ones knew the earlier numbers. The
conditions for the controls and for the two sectors left out were written down before the released script was run, but
after the result was known from an older script. The table of dates for 2027 was fixed on 2026-12-25. Corrections during
the work: the test with ASAS-SN and Gaia light was given in several forms that did not agree, and was replaced by one
test with made-up signals; the points flagged by ASAS-SN were left out only after a first result; one odd Gaia value was
noticed after the fit, and the note gives the result with and without it. The order of the orbital elements in DPAC's
correlation vector is assumed to be that of Gaia DR3.

**Note 15 (GJ 1001BC = Gaia DR4 4996141155411984128, added 2026-12-27).** The pair came from runs of a Claude model on 2026-12-22 that
compared older published orbits with Gaia DR4; the selection was made after seeing the data. Further runs from 2026-12-23 to 2026-12-26
measured the archive images, the camera scale and the north, fitted the orbit and searched for earlier records. The work was not blind to the
earlier orbit, to DPAC's period or to its own earlier results. Six reductions of largely the same frames were made by different runs; two of
them, on 2026-12-26, were made as checks after the orbit was known. Corrections during the work: an early table mixed reductions with different
pixel scales (13.24 to 13.27 mas per pixel) and was replaced by one with the scale measured on star clusters, which moved the total mass from
0.142 to 0.143 Msun and its error from 0.005 to 0.006; the model of the star image in the fifth reduction was made richer after the filters
disagreed, before any orbit fit; the artificial-pair tests of that reduction used fewer pairs than its rule had asked for; the note had said
that the background galaxy was not tested, which was then done. The original team was not asked before the note was posted.

**Note 16 (HD 47451 = Gaia DR4 3355773092148236288, added 2026-12-27).** The star came from runs of a Claude
model that looked in TESS for close pairs inside DR4 orbits of evolved stars; the fading was seen on 2026-12-26 when the
depths of several sectors were compared, so the selection was made after seeing the data. Further runs on 2026-12-26 and
2026-12-27 read older surveys and the DR4 spectra, fitted three-body models with two programs written separately,
checked each other's results and searched for earlier records. None of them was blind to the earlier numbers, and most
of them used the same files. Corrections during the work: older texts of ours said that DR4 gives no velocities for the
star, but it has 29 epoch spectra; one run had stated that the other way round of the outer orbit (tilt about 150 deg)
is excluded, which was wrong, because its fits for that way had started only at outer periods that miss the right one,
and a separate check found a much better fit there, so both ways are given; the errors of two TESS sectors were far too
large in the first data file of that check and were repaired after a look at the first result, which moved the
difference between the two ways from 85 to 129 in chi2; the first best models of the second program did not match the
end of the second dip of October 2021, which they had not seen, and those images were then added to the data; in one of
four made-up systems the search of the second program ended in a wrong solution; the test of a pair without a third star
was at first reported as failed by at least 126, while two of its runs were worse by only 27 and 32, under the limit of
50, and the note says so. One fit that ended in February 2027 was set aside after its result was seen (see the data
README). The control star for the TESS images and the depth of a control in STEREO/HI-2 failed. A
third, short reading of the TESS images and of the spectra, with its rule written first, was made on 2026-12-27; its
scripts are included, those of the fits are not. The authors of the earlier work on this triple were not asked before
the note was posted.

**What the software checks and what is trusted.** The catalogue values (Gaia DR4 and DR3, UKIRT Hemisphere Survey,
Pan-STARRS1, 2MASS) are taken as published. Spectral type, temperature and luminosity come from published relations
(Dupuy & Liu 2012; Filippazzo et al. 2015; Kirkpatrick et al. 2021), whose coefficients were transcribed from the papers
by an AI model. Masses come from interpolation in the Baraffe et al. 2015 and ATMO 2020 model tables. The refit of the
Gaia DR4 epoch astrometry reproduces the catalogue solution of three sources, but uses a simple model of where Alcor's
diffraction spikes fall. The limits of the search for further co-moving sources are image noise limits; no injection
tests were made. For notes 2-14 the orbits and DPAC's masses are taken from the DR4 tables as published; the masses derived
here ignore the correlations between the orbital elements. The joint fits with ExoPlanetLab are not reproduced by a script
in this repository; for note 3 the sampler reported poor mixing.

**What this means for use.** The notes are to be checked independently; nothing here is confirmed. Credit for
confirming, refining or refuting any of them belongs to whoever does that work. Questions, checks and corrections:
[GitHub issues](https://github.com/alejandrozarco/gaia-dr4-notes-2026/issues).
