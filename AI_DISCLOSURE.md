# AI disclosure

AI models produced the content of this repository: the catalogue queries, the analysis scripts, the tables, the figures
and the text. The repository owner chose what to pursue, directed the work and decided on scope and release. The owner
did not check the code or the numbers line by line, and no professional astronomer has reviewed them.

**Models.** Claude models (Anthropic), run through Claude Code, for the queries, the analysis, the figures and this package. A
draft of note 1 was also read by a second AI model (an OpenAI model, run through the Codex CLI); each point it raised was
re-checked before a change was made. Drafts of notes 2 and 4 were read by a separate run of a Claude model that worked from the
data only; no such pass was made on the drafts of notes 3, 5, 6, 7, 8 and 9 (they were read again on 2026-12-28, see below). Checks
made by AI models are not peer review.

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
- Note 3: none recorded. The Mann et al. 2019 relation for the star's mass was applied with coefficients recalled by an AI model,
  not copied from the paper; a comparison with its Table 6 on 2026-12-28 found them the same.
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
Update of 2026-12-31: runs of a Claude model looked for the lines of the pair in public CORALIE and APOGEE spectra with two
programs, fitted the TESS eclipses for both periods, and weighed the results. The later runs knew the earlier results. The
reason why two CORALIE velocities did not fit was found in these runs, and the note was corrected.

**Notes 9 and 10 (Gaia DR4 4283666073144236032 = HD 173195 and Gaia DR4 5870509841674585472, added 2026-12-07).** HD 173195
was picked out on 2026-12-03 by runs of a Claude model that looked through the DR4 tables for nearby stars; the source of
note 10 was selected on 2026-12-04 by runs that compared DPAC's line-integral and astrometric orbits of dwarf stars (the
selections are described in the notes). Further runs between 2026-12-03 and 2026-12-07 checked the epoch astrometry, the
epoch radial velocities and the epoch photometry (the last two read from ESA's bulk DR4 files), the neighbours and DPAC's
scan-angle diagnostics, and searched for earlier records. The numbers in the two notes were traced to stored files, and one was
still wrong (note 9 gave chi2 1.17 million where data file 18 has 11.7 million; corrected 2026-12-28); the tracing was done before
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

**Update after release (notes 6 and 8, 2026-12-08).** Note 8: a Claude model measured the eclipses of the twelve 2020-2021 TESS
sectors from QLP full-frame light curves in pre-registered rounds, refit the trends and the timing, and compared the APOGEE visit
and the eight CORALIE velocities on DACE with DPAC's 864-d orbit (scripts in `scripts/4656539225192186112/`). The first round's
control failed; a check on 30-min and 200-s light curves then showed a cadence effect, and the depth scale of the second round was
dropped before anything was public. Note 6: DPAC's mass warning (flag M) and FLAME's evolutionary stage are now stated; the flag's
definition is from the DR4 documentation. This was prompted by a later Zenodo preprint (2026-12-08) that reads the same flag.
Corrections during the work: the round-2 depth scale, as above (never public).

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

**Note 11 (Gaia DR4 5481734177988936576 = TOI-4505, added 2026-12-09).** TOI-4505.01 was flagged on 2026-12-07 by runs of a Claude
model that searched TESS objects of interest for slow changes of transit duration, with the selection rule and its threshold
written down before the search and calibrated on null copies of the same light curves. Further runs on 2026-12-08 removed the
star's pulsations, fitted the ASTEP transits on ExoFOP, measured per-transit times and compared them with a three-body integration
using DPAC's orbit; the timing and three-body tests and two later additions were written down with their times before their results
(data files 13, 13a, 13b; the first addition was written after a preview of 13 of the 100 orbit draws, which the file says). The
search for earlier records ran on 2026-12-08 and 2026-12-09. Before release the scripts were run again from a fresh folder
(`scripts/5481734177988936576/README.md`). Corrections during the work: the first ground-based fit used too coarse a grid of b and
read the 2023 ASTEP times with the wrong date offset; one partial 2023 transit that the pre-set rule labelled full was excluded by
hand, citing the ExoFOP coverage label (data file 05 includes it in its comparison; the note names it and does not use it); the
first timing script failed on the ground-based fits and was re-run in full; a printout gave two sinusoid amplitudes in days (units
only). The pre-set rule for the ground-based durations did not foresee that both the TESS trend and a constant duration could fail
through per-transit scatter; taken literally it gives "argues against" the trend, and the run's report (not included here) keeps
that and the reading "not decisive"; the note states both.

**Note 12 (Gaia DR4 5700697039585140608 = TIC 11303269, added 2026-12-12).** The star was picked on 2026-12-11 by runs of a Claude
model that collected DR4 stars listed by others as rows of public tables without a claim, ranked them and tested the best-ranked
ones; the selection was made after seeing the data. Further runs on 2026-12-11 and 2026-12-12 refitted the epoch astrometry, ran
the same refit on three control stars and a permutation test, and made the mass, photometry, kinematics and ephemeris calculations;
each test's pass conditions were written down with their times before the test (data file 10 for the refit). The search for earlier
records ran on 2026-12-11 and 2026-12-12. Corrections during the work: the first inclination formula in the refit had two terms
swapped and was fixed before the refit was run; the pre-stated check against DPAC's mass assumed no parallax bias, which was wrong
(DPAC's value is reproduced only with the bias subtracted); a first reading of "no GALEX coverage" came from incomplete tables and
was corrected; the first search for earlier records did not query the GAMS catalogue, which lists the star, and the note credits
it. The refit's pass conditions were set before the controls were run; the control star whose orbit radial velocities contradict
passed three of the four, so passing them says little on whether the orbit is real, and the note says so (corrected 2026-12-28).

**Note 13 (TOI-1131.01 = Gaia DR4 1625373404725030528, added 2026-12-15).** The star came from runs of a Claude model on 2026-12-13
that fitted the light-travel delay of DR4 orbits to per-sector TESS transit times of 433 TESS objects of interest; the test and its
pass conditions were written down with their times before the run results were opened. The two control systems were missing from
that search; they were run through the same code on 2026-12-14 and repeated the values of our earlier fits, which was their
condition (corrected 2026-12-28). Further runs on 2026-12-14 and 2026-12-15 queried DPAC's tables, fitted the DR4 per-transit
velocities, fitted the public ESL per-transit times and searched for earlier records. Corrections during the work: a first build of
the timing table missed 136 run files and was rebuilt before any fit; a labelling step of the search for earlier records overwrote
specific labels and was re-run in the right order; a draft of the note first argued from DPAC's flux ratio that the companion is a
pair, which does not hold for a luminous host, and the argument was removed. The odd and even depths (added 2026-12-29) were
measured by runs of a Claude model on 2026-12-28 and 2026-12-29 after a run had read the lost-transits file. The second of the
planned checks failed its rule; a further run then wrote its own code and rule without being told the earlier results, and passed.
SPOC's validation reports, which print equal depths, were read only after these checks, and the fourth check was made because of
them. The runs share the model and the TESS data, so their agreement is no independent confirmation.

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

**Corrections after release (notes 1-16; 2026-12-28).** Under the owner's direction, runs of a Claude model read the sixteen notes
again against the data files of this repository and searched again for records by others (2026-12-27 and 2026-12-28). The changes
were drafted, checked and corrected in several rounds, in which separate runs compared the new numbers, names and dates with
sources that they opened themselves. Then seven runs read all notes, this file, `README.md` and the release text from top to
bottom, each a part of them, and seven more tested the points of these readers against the data files before they were applied;
three more then checked the applied changes, each a part of them. These readings found older sentences, already public, that said
more than the data files or a source do; the numbers recomputed for them come from one program each. What changed:
- Note 1 gave 35-60 mas as the average north offset of the optical image positions, a value that one outlying night had raised, and
  did not say that without that night the image motion differs from DR4 with chi2 16.0 for two degrees of freedom.
- Note 2 did not state DPAC's mass warning (flag M), and gave 2001 d as the span of the 722 epoch values used (1900 d).
- Note 3 gave a range for the star's mass that left out two values of its own data files (0.18 and 0.23 Msun), said that no effect
  of the flares was seen, which had not been tested, and gave about 300 ppm as the largest depth in the TESS light (the strongest
  boxes are 270-330 ppm deep).
- Note 4 still said that no other record of the companion and no published result from the Gemini images had been found, and did
  not credit a bare table row that was public before it (viik2k/lodestar, 2026-11-30).
- Note 5 gave four segments for DPAC's rotation period (two are used). Its "halves of the time span" are halves of the
  observations; split at the middle of the time span the difference between them is 2.2 sigma, not 3.1. The same words are
  corrected in notes 6, 7, 9 and 10.
- Note 6 did not state that the parallax is 14.0 times its error, below published limits for such orbits, and gave the companion
  mass as the inverse cube of the parallax (here about the inverse square).
- Note 7 called DR4's scan-angle diagnostic unremarkable; astro_scanangle_sig35 is 4.36, above the limit of 3.7 that the `gbms`
  catalogue paper uses. It quoted a companion mass from a census by others as for a white dwarf of 0.65 Msun where that column is
  for 0.60 Msun. It said that its two halves agree less well than those of the other notes; those of note 5 differ about as much.
  The VaultSpark entry was brought up to date.
- Note 8: `CITATION.cff` and `.zenodo.json` said that eight CORALIE velocities agree with the orbit; six do, the last two were left
  out.
- Note 9 gave chi2 1.17 million where data file 18 has 11.7 million, and named the Gaia Collaboration among the authors of
  arXiv:2612.02782, which is by Bashi, Mazeh et al. Notes 9 and 10 did not name, under "Earlier records", table rows by others that
  they describe further down. Note 9 did not say that its two halves of the data were compared with position, proper motion and
  parallax held fixed.
- Note 11 called DPAC's `rvs_two_body_orbit` row an independent spectroscopic orbit; only its velocity amplitude and systemic
  velocity are fitted to the spectra (notes 2, 8 and 9 and the opening of note 10 now say so too). It still carried an editing
  marker; it said that the transit duration "rises smoothly over 2018-2025, from about 445 min", while the 2018-19 value depends on
  the version of the light curves and on the fit; it gave one sign for the comparison of a step with a line, while the two versions
  give opposite signs; its slope range did not cover all variants of data file 03; it counted one ASTEP transit of 2025 as two; it
  gave 36-144 deg for the mutual inclination (33-147 deg); it gave the share of orbit draws that fit both tests only for the larger
  timing errors (95 of 101; 86 with the errors as adopted); it did not say that the period searches on the original light curves
  miss 636 d, nor that the error of 0.8 min/yr of its slope holds only for one fixed a/R; it called a duration search of
  derek/transit-trials not yet run, which had run a few hours before the note was posted; and it described the addenda to its
  timing rule wrongly. Earlier work that it had left out is now named (jpdeleon/quicklook, more of derek/transit-trials, the label
  "FP" of the ExoMiner++ catalogue, tags on Planet Hunters TESS Talk), and so are two velocity rows in tables by others and a
  duration search whose per-sector fit does not show the trend (jpdeleon/ql_search_tdv), all posted after the note.
- Note 12, its README row and this file said that a control star whose orbit velocities contradict passes the same tests; it passes
  three of the four. The note now gives the DR3 and DR2 parallaxes beside that of the DR4 orbit.
- Note 13 did not credit a table row committed 96 minutes before it, called earlier fits of ours "expected" values, and its
  estimates of a brown dwarf's velocity and of the companion's light were off.
- Note 14 did not state DPAC's mass warning (flag M) either; TESS has data on about 30 % of the outer orbit, not on half of it, as
  its README row said; and its mass ratio is from the TESS times and DPAC's orbit, not "from TESS alone", as `CITATION.cff` and
  `.zenodo.json` said. One credit was added (arXiv:2612.32025).
- Note 15 gave October 2027 and all months from May 2028 as dates for images of the arc that has none (it is November 2027 to about
  12 May 2028), said that its data file 10 names all records found, and called the images "almost all" the original team's (14 of
  the 21 positions). The period estimate in Golimowski et al. (2004) is now named.
- Note 16 did not name two DPAC rows for its star, one of them with flag M and with a companion mass (0.71-1.71 Msun, for at most
  0.29 of the giant's light) below that of the pair in the note's models (2.6-2.9 Msun).
- Later records by others are now listed in notes 1 to 6 and 8 to 12; the list of note 7 was extended and note 13 names one later
  table row. Notes 2 to 12 now give the row of their star in the OpenOrbit catalogue (El-Badry et al., arXiv:2612.30798), and note
  13 says that its star has none. The lists hold what the searches found; a search does not reach every record. The values of the
  GAMS catalogue that were added are as read on 2026-12-27 (notes 3, 4 and 5: 2026-12-28).
- Smaller points: README rows 2, 4-12 and 14-16 and the README lines on the layout and on the data used; the sentences on notes 8,
  11, 14 and 15 in `CITATION.cff` and on notes 8 to 11, 14 and 15 in `.zenodo.json`, and two keywords there; the list of image
  sources in `LICENSE`; file descriptions or rows in the data or script folders of notes 2, 5, 6, 7, 11 and 13 to 16; and some
  sentences of this file.

In the notes, changes of substance carry their date; small changes of wording and of single numbers, and those in `CITATION.cff`
and `.zenodo.json`, do not. For the corrections the TESS durations of note 11 were not measured again (for the separate measurement
added on the same day, see the end of this paragraph); the corrected sentences were compared with its data files 02, 03 and 06.
Corrections during the work: the draft gave a slope range for note 11 that did not hold for one variant of data file 03, gave one
Zenodo record by its upload date and not by its printed date, gave only the last version of another, and its lists of later records
read as complete; the checking run found these. Added on the same day: for note 5, which scan-angle term lowers chi2 most; for note
14, how the star was picked; for note 15, a test of Gaia's per-transit G magnitudes of the blend against the orbit (rule written
before the data were opened; two programs on the same raw data, and later re-fits of the stored table); for note 16, the masses
from a joint fit of the 29 spectra by two methods on the same spectra (one program each) and the flux ratio that a pair of 2.6 to
2.9 Msun needs with the DR4 orbit; for notes 9 and 10, one sentence each that the epoch spectra of the star have still not been
read; for note 11, two remarks on its own fits (one free shape number per sector; the sense of the eccentricity that Dong et al.
2021 suggest) and a separate measurement of its duration slope and of a/R from the same TESS light curves by two programs written
by runs of a Claude model (rules for the slopes logged beforehand; the fits with a/R free were added after the main results had
been seen, except the year-group fit of one program; neither blind to the note's values; data file 03a).

**Note 17 (eclipsing giants, added 2026-12-28).** The stars came from runs of a Claude model on 2026-12-25 that looked
on Harvard plates and in ASAS-SN for dimmings of giants with DR4 orbits at the times when the partner should be behind;
stars were kept because their dips were seen. Later runs fitted the times, fixed the table of dates for 2027 on the same
day, compared the times with the DR4 epoch velocities, and repeated the main steps with separate code. All of them use
the same public data and the numbers were known to the later runs, so these are checks of the method, not independent
confirmations. The search for earlier records ran from 2026-12-25 to 2026-12-28; late in it a run found that
rve08/tess-drift (GitHub) had made the same result for TYC 8331-1279-1 public on 2026-12-26, which is credited.
Corrections during the work: one of twelve stars was dropped when an earlier listing by Wallner was found; an early
draft said that Juenemann's catalogue has only one dip of Cl Melotte 20 243, while its later release has the returning
dip, which is credited now; an early draft said that TESS does not show the dip of TYC 3732-223-1, which the raw light
does; the expected time of the end of that eclipse was given 0.18 d too early in the drafts (the start of the rise
instead of its middle) and was corrected before release; the test with the last 700 days left out was given for ten
stars, one of which was the dropped one, so it is nine; the shape of the shallow eclipse of TYC 8331-1279-1 came out
differently when the script was run again before release, and both shapes are given. The models behind the temperatures,
sizes and masses are not included.

**What the software checks and what is trusted.** The catalogue values (Gaia DR4 and DR3, UKIRT Hemisphere Survey, Pan-STARRS1,
2MASS) are taken as published. Spectral type, temperature and luminosity come from published relations (Dupuy & Liu 2012;
Filippazzo et al. 2015; Kirkpatrick et al. 2021), whose coefficients were transcribed from the papers by an AI model. Masses come
from interpolation in the Baraffe et al. 2015 and ATMO 2020 model tables. The refit of the Gaia DR4 epoch astrometry reproduces the
catalogue solution of three sources, but uses a simple model of where Alcor's diffraction spikes fall. The limits of the search for
further co-moving sources are image noise limits; no injection tests were made. For notes 2-14, 16 and 17 the orbits and DPAC's masses
are taken from the DR4 tables as published; note 15 fits its own orbit and quotes DPAC's for comparison (range brought up to date
on 2026-12-28). The masses derived from the catalogue rows ignore the correlations between the orbital elements. The joint fits
with ExoPlanetLab are not reproduced by a script in this repository; for note 3 the sampler reported poor mixing.

**What this means for use.** The notes are to be checked independently; nothing here is confirmed. Credit for
confirming, refining or refuting any of them belongs to whoever does that work. Questions, checks and corrections:
[GitHub issues](https://github.com/alejandrozarco/gaia-dr4-notes-2026/issues).
