# Gaia DR4 notes, 2026

Status: comparisons of public catalogue and survey data, not peer reviewed. Date of this record: 2026-12-27 (UTC). Author: A. Zarco.

> [!IMPORTANT]
> **Produced by AI models** under the direction of the repository owner; not peer reviewed, and not checked by a
> professional astronomer. See [`AI_DISCLOSURE.md`](AI_DISCLOSURE.md). The notes are meant for independent follow-up and are not
> discoveries; nothing here is confirmed and no priority is claimed. Credit for confirming, refining or refuting what a note
> describes belongs to whoever does that work. To refer to this record, please cite the archived repository: Zenodo,
> [doi:10.5281/zenodo.24787987](https://doi.org/10.5281/zenodo.24787987) (all versions; v0.1: [10.5281/zenodo.24787988](https://doi.org/10.5281/zenodo.24787988); v0.2:
> [10.5281/zenodo.24789046](https://doi.org/10.5281/zenodo.24789046); v0.3, which corrects note 1:
> [10.5281/zenodo.24789661](https://doi.org/10.5281/zenodo.24789661); v0.3.3, which adds notes 6 and 7:
> [10.5281/zenodo.24836220](https://doi.org/10.5281/zenodo.24836220); v0.3.4, which adds note 8:
> [10.5281/zenodo.24862692](https://doi.org/10.5281/zenodo.24862692); v0.3.5, which updates note 7:
> [10.5281/zenodo.24872233](https://doi.org/10.5281/zenodo.24872233); v0.3.6, which adds notes 9 and 10:
> [10.5281/zenodo.24979033](https://doi.org/10.5281/zenodo.24979033); v0.3.7, which updates notes 6 and 8:
> [10.5281/zenodo.24986686](https://doi.org/10.5281/zenodo.24986686); v0.3.8, which updates note 1:
> [10.5281/zenodo.24989908](https://doi.org/10.5281/zenodo.24989908); v0.3.9, which adds note 11:
> [10.5281/zenodo.25009919](https://doi.org/10.5281/zenodo.25009919); v0.3.10, which adds note 12:
> [10.5281/zenodo.25111157](https://doi.org/10.5281/zenodo.25111157); v0.3.11, which updates note 1:
> [10.5281/zenodo.25196346](https://doi.org/10.5281/zenodo.25196346); v0.3.12, which adds note 13:
> [10.5281/zenodo.25252341](https://doi.org/10.5281/zenodo.25252341); v0.3.13, which updates note 7:
> [10.5281/zenodo.25503098](https://doi.org/10.5281/zenodo.25503098); v0.3.14, which adds note 14:
> [10.5281/zenodo.25683952](https://doi.org/10.5281/zenodo.25683952); v0.3.15, which adds note 15:
> [10.5281/zenodo.25693273](https://doi.org/10.5281/zenodo.25693273)).
> Questions, checks and corrections: [GitHub issues](https://github.com/alejandrozarco/gaia-dr4-notes-2026/issues).

This repository holds short notes on objects in the public Gaia DR4 tables (released 2026-12-02; ESA/Gaia/DPAC) that may
be worth a closer look by someone with the means to follow them up. Each note states what was compared, what was not
checked, and which earlier records were searched for (under which names, in which sources and when). Earlier public records of the same objects are credited where they
were found.

## Notes

| # | object | note | open points | earlier public records found |
|---|---|---|---|---|
| 1 | Gaia DR4 1565090038328509696 | [a possible early-L companion of Alcor (80 UMa) at 33"](docs/1_Gaia_DR4_1565090038328509696.md) | no spectrum; no radial velocity; not shown to be bound | Gaia DR4's own tables list the source as an ultracool-dwarf candidate and, in `gbms_multiples` (Gaia Collaboration 2026, arXiv:2612.03434), as a candidate co-moving companion of Alcor; J. Gagne's DR4 hackday list of ultracool-dwarf candidates within 200 pc (Zenodo, 2026-12-03, about two hours before version 0.1 of the note) also lists it, without a statement about Alcor (credited in the note since v0.3.8); no other record of it as a companion of Alcor was found in the sources searched (listed in the note) |
| 2 | Gaia DR4 2834109972144324864 (TIC 242446757) | [a subgiant in a 1091-d orbit with a possible dark companion of about 1.5-1.6 Msun](docs/2_Gaia_DR4_2834109972144324864.md) | no spectra outside Gaia; a luminous inner pair is not ruled out; selected after seeing the data | none found in the sources searched (listed in the note); the orbit and DPAC's mass are in the DR4 tables |
| 3 | Gaia DR4 6383229053001389312 (LEHPM 4415) | [a mid-M dwarf at 19.4 pc with a possible brown-dwarf companion of about 62 MJ in a 12.47-d orbit](docs/3_Gaia_DR4_6383229053001389312.md) | no radial velocities outside Gaia; the refit's ranges may be too narrow | the orbit and the mass are DPAC's own (DR4 tables); the star is in the dr4cast lists (Zenodo 10.5281/zenodo.22968734); Kirkpatrick et al. 2024, Whiting et al. 2023 and Abreu et al. 2025 had marked it as a possible binary |
| 4 | Gaia DR4 332248057157474176 (WDJ020915.51+380425.92) | [the Gaia DR4 orbit of a known white dwarf + massive companion candidate](docs/4_Gaia_DR4_332248057157474176.md) | nature of the companion; an inner pair is not ruled out | Nelemans et al. 2026 (arXiv:2611.36976): the candidate and its interpretation are theirs; DPAC's DR3 and DR4 tables give the orbit and a lower limit on the companion mass |
| 5 | Gaia DR4 2377953104931858944 (G 275-26) | [a mid-M dwarf at 30.7 pc with a possible brown-dwarf companion of about 47-51 MJ in a 20.15-d orbit](docs/5_Gaia_DR4_2377953104931858944.md) | no radial velocities outside Gaia; DPAC's scan-angle flag is set for the star; the two halves of the astrometry differ in one orbit constant | the orbit and the mass are DPAC's own (DR4 tables); the star is in the dr4cast planet list (Zenodo 10.5281/zenodo.22968734); Gaia DR3 already showed excess astrometric noise and velocity scatter |
| 6 | Gaia DR4 4189125046835748352 (TIC 387594744) | [a metal-poor dwarf in an 887-d astrometric orbit with a possible dark companion of about 2 Msun](docs/6_Gaia_DR4_4189125046835748352.md) | astrometry only, no radial velocity; the mass depends steeply on a small parallax; an inner pair is not ruled out; DPAC's mass for the star is flagged (M); selected after seeing the data | Zenodo records of 2026-12-02 and 2026-12-03 by an independent researcher listed the star as a compact-companion candidate (found after the note was public; credited in the note; removed from Zenodo on 2026-12-05); the orbit and DPAC's mass are in the DR4 tables |
| 7 | Gaia DR4 3431656505612377856 (WDJ060035.26+291456.90) | [a faint white-dwarf candidate in a 951-d astrometric orbit with a possible dark companion of about 1.6 Msun](docs/7_Gaia_DR4_3431656505612377856.md) | G = 20.2; no spectrum; the two halves of the astrometry differ; the DR3 and DR4 parallaxes differ (the DR3 values are consistent with the DR4 orbit seen through DR3's observations, which DR4 shares, while the DR2 comparison is not a pass under the note's rule; added 2026-12-21); fewer than two orbital periods covered; without the 2016 observations the companion mass is about 1.2 Msun (added 2026-12-05) | W. Myung's Zenodo data files of 2026-12-03 list the source as a candidate (found after the note was public; credited in the note); a ranked table of a GitHub DR4 dark-companion search (RajveerKapoor/aliens, 2026-12-02) also lists it (found later; credited in the note, added 2026-12-21); W. Myung's research note of 2026-12-04, posted after the note, reports the dependence on 2016 (credited); the orbit and DPAC's mass limits are in the DR4 tables; a white-dwarf candidate of Gentile Fusillo et al. 2019; later listings by others (GitHub and Zenodo records, VaultSpark, and Nelemans et al. 2026, arXiv:2612.22381) are credited in the note (added 2026-12-21) |
| 8 | Gaia DR4 4656539225192186112 (TOI-124, TIC 29831208) | [a 1.84-d eclipsing pair that is possibly the companion on the Gaia DR4 864-d orbit, with eclipses that are getting shorter and shallower](docs/8_Gaia_DR4_4656539225192186112.md) | inner period 1.84 or 3.69 d; cause of the change not settled; neighbours not excluded by depth alone | TFOP/ExoFOP notes (SB1, "probable triple", 2018-2021); Mueller-Horn et al. 2026 (DR3 candidate row); same kind of result for another star in Duan, Xiao & Feng 2026 (arXiv:2611.41608) |
| 9 | Gaia DR4 4283666073144236032 (HD 173195, TIC 170168990) | [a K dwarf at 19.9 pc in a 557-d orbit seen edge-on, with a possible dark companion of about 0.63 Msun, consistent with a white dwarf](docs/9_Gaia_DR4_4283666073144236032.md) | the companion is not seen; no radial velocities outside Gaia; the mass depends on the adopted mass of the star | the result is DPAC's: DR4 orbit, companion mass and white-dwarf-candidate flag (flag defined in Gaia Collaboration, Segransan et al. 2026, arXiv:2612.06171) and line-integral velocity amplitude (Gaia Collaboration, Bashi et al. 2026, arXiv:2612.02782); neither paper names the star |
| 10 | Gaia DR4 5870509841674585472 (TIC 208094101) | [a G dwarf in a 136.6-d astrometric orbit with a possible dark companion of about 1.2-1.4 Msun](docs/10_Gaia_DR4_5870509841674585472.md) | a massive white dwarf is as possible as a neutron star; the light share has a 2-sigma limit of about 0.2; crowded field near the Galactic plane | the result is DPAC's: DR4 astrometric orbit, line-integral orbit (method of Bashi, Mazeh et al., arXiv:2612.02782) and companion mass of 1.40 Msun; the star's DPAC row is also in a raw stage-1 table of the GitHub project thedavidwilson/gaia-dr4-dark-remnants (2026-12-05); the GitHub repository danielJAmoils/gaia-dark-companions listed the star as a neutron-star-range dark-companion candidate on 2026-12-07, before the note |
| 11 | Gaia DR4 5481734177988936576 (TOI-4505, TIC 150299840) | [a lengthening transit of the planet candidate TOI-4505.01 and the 636-d companion in DPAC's orbit tables](docs/11_Gaia_DR4_5481734177988936576.md) | the timing test is not decisive (it depends on how the star's pulsations are removed); the ground-based durations scatter; the planet is a candidate without a mass; the cause of the duration change is not shown | the orbits and the companion mass are DPAC's (DR4 tables); Dong et al. 2021 named the transit-timing variations; a Zenodo exomoon-search table (2026-12-06) lists a duration statistic for the planet without comment; the GitHub repository derek/transit-trials re-tested the planet and recorded the DR4 orbit for it (2026-12-02); no earlier record of a duration change or of a link to the companion was found in the sources searched (listed in the note) |
| 12 | Gaia DR4 5700697039585140608 (TIC 11303269) | [a K dwarf in a 1412-d astrometric orbit with a possible dark companion of about 1.3-1.7 Msun](docs/12_Gaia_DR4_5700697039585140608.md) | no radial velocity: the orbit is tested only with Gaia astrometry, and a refit that passes the same tests also reproduced an orbit that radial velocities contradict; a massive white dwarf is as possible as a neutron star; an inner white dwarf + M dwarf pair is not excluded; one GitHub repository could not be searched | the orbit and DPAC's companion mass of 1.49 Msun are DPAC's; the GAMS triage catalogue (Shahaf et al., arXiv:2612.15890, 2026-12-09) places the orbit in its class III (companion of at least 1.48 Msun) without naming the star in the paper; the star is a row, without a claim, of tables in Zenodo 10.5281/zenodo.24883529 (S. Stahl, 2026-12-06), of the GitHub repository Wilhelm-svg/Gaia-Long-Dimming-Discovery-Project (2026-12-09) and of a sample table in Zenodo records of G. Kumar |
| 13 | Gaia DR4 1625373404725030528 (TOI-1131.01, TIC 198213332) | [TESS transit times that follow the Gaia DR4 1375-d orbit of the host with the sign and size expected for the companion](docs/13_Gaia_DR4_1625373404725030528.md) | the two timing measurements use the same TESS light curves; s is 1.9-2.3 sigma from DPAC's central mass ratio; the 0.12" companion B and unrelated stars are not excluded as the source; ETD O-C points behind a login and 17 large Zenodo records were not read | the pairing of the TOI with the DR4 SB1 orbit is J. Eastman's (jdeast/EXOZIPPy issue #644, 2026-12-03); the orbit and masses are DPAC's; the per-transit times used for the second measurement are K. Pearson's (Exoplanet Science Lab); census rows of munimtechnologies/gaia-orbit-transits and derek/transit-trials; the possible-EB and false-positive notes of Guerrero et al. 2021, Triple-9 and TFOP |
| 14 | Gaia DR4 537103772247395456 (TIC 407212972) | [a possible close eclipsing pair as the companion of a giant on the Gaia DR4 671.7-d orbit](docs/14_Gaia_DR4_537103772247395456.md) | the timing rests on TESS alone; ASAS-SN and Gaia light give only weak support; TESS saw about half of the outer orbit | the orbit is DPAC's; the 0.83-d signal is in Green et al. 2023 and in DPAC's tables; GAMS does not exclude a close pair; the GitHub project oddurs/starbuster made the same kind of timing test on the star (2026-12-26), below its own limit and without a grade |
| 15 | Gaia DR4 4996141155411984128 (GJ 1001BC, LHS 102BC) | [a possible 2.0-yr relative orbit of a known L-dwarf pair, from archive HST and VLT images with Gaia DR4](docs/15_Gaia_DR4_4996141155411984128.md) | no image near periastron; the error of the total mass (0.143 +- 0.006 Msun) is partly a judgement; the separate masses are not measured; the original team was not asked before posting | the pair, almost all of its images and a preliminary 4.1-yr orbit (2006-2007) are the work of D. Golimowski, D. Minniti, T. Henry and H. Ford; the 717-d orbit of the light centre and its explanation are DPAC's (DR4 tables; arXiv:2612.15775); OpenOrbit (arXiv:2612.30798) and the GitHub repositories Zer0codestuff/exploringtheuniverse, TheWingTheWong/wobble and phillippro/Gaia-DR4 also fitted the Gaia signal; 282 records are listed in the note's data |

## Layout

- `docs/` : one page per note (the text of the record).
- `data/<Gaia DR4 source id>/` : the catalogue rows used and the derived tables, with a `README.md` describing each file.
- `scripts/<Gaia DR4 source id>/` : the scripts that produced the tables, with a `README.md` (notes 1-8 and 11-15; notes 9 and 10 have
  no script folder: the `README.md` of their data folders says how each derived file was made).
- `scripts/common/` : `mass_from_catalogue_row.py`, the companion mass from a DR4 orbit row (notes 2-7, 9 and 10).
- `figures/` : figures referred to by the notes.
- `MANIFEST.sha256` : SHA-256 checksums of all files (`shasum -a 256 -c MANIFEST.sha256`).

## Data and reproduction

The tables are computed from public products: Gaia DR4 and DR3 (ESA Gaia Archive), the UKIRT Hemisphere Survey (WFCAM
Science Archive), Pan-STARRS1 DR2 (MAST), 2MASS (IRSA), TESS light curves (MAST), ground-based
light curves on ExoFOP and VizieR, HST and VLT/NACO images (MAST and ESO Science Archive; note 15). The scripts are included as they were run, with local
folder names replaced by `work/` and the archive login helper replaced by an anonymous session (the Gaia DR4 tables used
here are served without a login). The scripts were written step by step during the work and are not a single pipeline;
`scripts/<id>/README.md` says which of them were re-run from this folder and reproduce the data files, and which need
downloads that are not included (survey images, model grids, TESS light curves). The joint fits of notes 2 and 3 were
made with ExoPlanetLab v1.0.0 (github.com/hobbsSe/ExoPlanetLab, GPL-3.0), which is not included; its configuration files
and the summary numbers are. Package versions are in `requirements.txt`.

## Licences and credit

Text, figures and derived tables: CC BY 4.0. Scripts: MIT. Rows copied from public archives remain under the terms of
their providers. See [`LICENSE`](LICENSE). Gaia DR4: Gaia Collaboration (2026), doi:10.57780/esa-da4c46f.
To refer to this material, see [`CITATION.cff`](CITATION.cff).
