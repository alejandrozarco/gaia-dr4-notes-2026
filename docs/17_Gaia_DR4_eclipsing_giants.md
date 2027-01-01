# Possible eclipses of a hidden hotter star in ten giants with Gaia DR4 orbits of 39 to 1522 days, and one open case

Note compiled by A. Zarco with AI assistance (Anthropic's Claude), 2026-12-25 to 2026-12-28 (UTC); corrected 2026-12-31 (see the remarks marked with that date). The orbits and the
epoch velocities are read from the public Gaia DR4 tables and files (released 2026-12-02; ESA/Gaia/DPAC), the light
comes from public surveys. The other numbers are derived here and have not been peer reviewed. This note is meant for
follow-up; no priority is claimed. For two of the stars, Cl Melotte 20 243 (F. Juenemann) and TYC 8331-1279-1
(rve08/tess-drift), the same result was public before (below).

Gaia DR4 gives orbits for many giants with a faint or hidden partner. For eleven bright ones we looked in public
photometry at the times when the partner should pass behind the giant. All eleven get fainter there, again and again, in
ASAS-SN, on Harvard plates (DASCH) and, for some, in ASAS-3 and TESS. In ten of them this is consistent with an eclipse:
the giant hides a hotter star. In TYC 8698-1176-1 the dips come back at the right time, but what makes them is open.

**Table 1.** Times and depths from plates, ASAS-3 and ASAS-SN only. Times are BJD (TDB) (plate times are not corrected
to the barycentre, up to 0.006 d). Length is at half depth. The plate depths have errors of 0.05-0.1 mag. "Next" is
the next main mid-eclipse after 2026 (UT). Its error is not measured: it is set to 5 per cent of the length, a floor
we chose, and the fit alone gives errors about 2 to 8 times smaller (only for TYC 1315-689-1 the fit gives more than
this floor). More digits, and the errors of period and mid-eclipse, are in data file 05.

| star | Gaia DR4 | period (d) | mid-eclipse | length (d) | depth blue / g / V (mag) | next |
|---|---|---|---|---|---|---|
| TYC 6539-352-1 | 5615361468257518208 | 719.965(19) | 2457410.22(8) | 47.2 | 0.62 / 0.27 / 0.13 | 20 Nov 2027 +- 2.4 d |
| TYC 8331-1279-1 | 5939302470266497024 | 96.4836(2) | 2457895.06 | 3.1 | 0.22 / 0.20 / 0.18 | 28 Feb 2027 +- 0.2 d |
| TYC 1315-689-1 | 3369965588238558976 | 1550.52(18) | 2457842.5(5) | 56 | 0.31 / 0.23 / 0.14 | Dec 2029 +- 4 d |
| TYC 8319-1664-1 | 5935571582471153280 | 824.47(4) | 2457375.0(3) | 26 | 0.26 / 0.15 / 0.08 | 1 Apr 2027 +- 1.3 d |
| TYC 7870-63-1 | 5972257887441924608 | 168.336(1) | 2457993.81(11) | 7.7 | 0.34 / 0.27 / 0.17 | 3 May 2027 +- 0.4 d |
| TYC 4313-1117-1 | 540653682971864192 | 112.7279(4) | 2457890.41 | 3.5 | 0.25 / 0.16 / 0.13 | 2 Apr 2027 +- 0.2 d |
| TYC 2917-1206-1 | 194573391584244352 | 79.3730(3) | 2457901.77 | 5.5 | 0.37 / 0.27 / 0.18 | 9 Mar 2027 +- 0.3 d |
| TYC 3664-1733-1 | 423095067969381120 | 72.3005(1) | 2457918.06 | 0.8 | 0.53 / 0.44 / 0.38 | 24 Feb 2027 +- 0.04 d |
| TYC 3732-223-1 | 272397172493175808 | 61.8988(2) | 2457965.20 | 3.2 | 0.16 / 0.10 / 0.08 | 26 Jan 2027 +- 0.2 d |
| Cl Melotte 20 243 | 434868775916363648 | 38.5363(1) | 2457927.88 | 1.7 | 0.20 / 0.17 / 0.14 | 29 Jan 2027 +- 0.1 d |
| TYC 8698-1176-1 (open case) | 5887515953657487744 | 1740.69(15) | 2459630.8(1.1) | 102 | 0.43 / 0.42 / 0.42 | Sep 2031 +- 5 d |

**Earlier records.** Two entries have the same result as ours. The first is star card 1860 of F. Juenemann (Zenodo
25581101, release 2.0, 2026-12-23; the same in release 2.1.0, 25637048). It gives a dip of Cl Melotte 20 243 that returns in
three ASAS-SN series with 38.54 d, 0.12-0.13 mag deep and 1.87 d long. It is program output and the star was not
examined there, but the numbers agree with ours, so the credit goes there. An earlier release (25384688, 2026-12-18) had
one dip of the star in the DR4 photometry. The second is rve08/tess-drift (GitHub, public since 2026-12-26, commit
fbd022c5), made by several AI systems with one person and by its own words not reviewed. It lists TYC 8331-1279-1 among
100 stars that eclipse on their DR4 orbit: a dip in 17 of 17 covered laps of ASAS-SN and twice in TESS, a second eclipse
at phase 0.574, and 96.499(2) d. It also calls the 9.315 d of DR4 wrong. It was public before this note, so the credit
goes there. For the other nine we found nobody who stated an eclipse at the orbital period before this note (two of them have later entries, see "Also added on 31 December"). The search is not complete
("Searched"), so somebody may have seen them.

The idea is not ours either. Eclipses at the conjunctions of Gaia orbits were searched by Wallner (Zenodo 24677051,
24985641; that work lists TYC 2337-1541-1, which we therefore leave out), Banyal et al. (24547891), Chopard-Vilhem
(24025988, 23986126), Russell (25082089, who also describes giants with hot partners), the SkyDex project
(West-Roberts on HD 107693; minimumnz, 31 eclipsers in TESS), Mukhanov (24923266), Tekulapally (25226268), Kadlec
(25320279), Snowstar38 (GitHub, eclipses-by-appointment), Morawski (Zenodo 23351697, "Eclipses by appointment",
October 2026, DR3 orbits), Crick (25632274, a fixed table of 394 eclipses of 18 DR4 orbits for 2027-2029) and Clinton
(25485507, 25539040, 25548218: two other giants with eclipses in ASAS-SN and DR4, TYC 3625-1772-1 and Gaia DR4
469659419765261312, with dates for 2027), Page (25677049, a fixed table of 1568 times in 2027 for DR4 orbits, 204 of
them for 15 eclipsers), Kapsoulis (25305276, 176 eclipsers of 10.9 to 231.5 d on DR4 orbits), oddurs/starbuster
(GitHub, 27 December: 922 stars that eclipse on their DR4 orbits, and a calendar for 2027) and rve08/tess-drift (100
long eclipsers along DR4 orbits). Apart from TYC 8331-1279-1 in the last one, none of our stars is among their
results, as far as we could read them. For giants with compact partners, Bhattacharya and Bhattacharyya
(arXiv:2612.35582, 21 December 2026) compare the DR4 conjunction of the eclipsing symbiotic star CI Cyg with its known
eclipses (17 +- 11 d apart) and predict X-ray eclipses by the giant of IGR J16194-2810; other stars than ours. Table 2
has what we found per star; the full list, with the bare rows, is data file 08.

On 27 December 2026 T. Dosani published notes on other bright eclipsing stars with Gaia DR4 orbits: HD 16025 (Zenodo
25684461), fourteen stars (25685033), CD-24 6590 and TYC 6562-2102-1 (25687958) and the pulsating giant HD 54506
(25696123). On 28 December T. J. Schultz (25311293) published a search in TESS for eclipses of 386 evolved stars at
the conjunctions of their double-lined DR4 orbits, with eclipses in 29 systems, 5 of them uncertain. None of our
eleven stars is in these records.

Added on 31 December: a list of 523,038 DR4 sources sorted by machine ("Gaia Hunter", Zenodo 25707739, 28 December) has
TYC 3732-223-1 under "binary with a hidden cold white dwarf". It is a class label from catalogue values, without a
period or an eclipse. S. Liang (Zenodo 25710440, 28 December), a study of eclipse depths that change, has TYC
8331-1279-1 with the 9.315 d of DR4 and TYC 7870-63-1 and Cl Melotte 20 243 in its table of orbits by inclination,
without eclipses for the last two.

Also added on 31 December: Matt (@millarm; SkyDex, GitHub dexes-org/skydex, 30 and 31 December) lists TYC 4313-1117-1
and TYC 3732-223-1 among 23 candidate eclipsing red giants from TESS and Harvard plates, and A. Agola (a follow-up in the same repository, 31 December) finds the
eclipses of both in ASAS-SN: 112.7271(47) d and 61.8994(20) d. Periods and next dates agree with ours within 0.1 d; the
eclipses are somewhat longer there (3.9 and 4.0 d). P. Novak (Zenodo 25701939, 28 December) has 169 eclipsing giants on
Gaia orbits, none of ours. The table of L. Bustabad Alonso (Zenodo 25745976; GitHub luisbustabad-inv), a
search for dark companions, puts six of our eleven stars in its group for luminous companions, eclipsers and triples, and four
in its group of refuted or doubtful cases by an automatic rule, because DPAC lists these four as long-period variables.

**Table 2.** Public before this note. "Green" is the list of short TESS periods of Green et al. (2023), which seems to
hold every star searched; all of these have score 0 and may mean nothing. GAMS and OpenOrbit list seven and eight of the
eleven with inclinations of 78 to 97 degrees, so that these orbits are seen nearly edge-on was public.

| star | DR4 orbit (d) | light periods in public lists | other listings |
|---|---|---|---|
| TYC 6539-352-1 | 720.2 | DR4 long-period variable, 714.8 +- 13.0 d, equal to the orbit; ASAS-SN and VSX variable without period; Green 6.57 d | DR3 orbit 725.6 d; red supergiant candidate (ApJ 998, 307); perhaps in Wallner's sample; Pyo |
| TYC 8331-1279-1 | 96.48 | **96.50 d, eclipses on the orbit (rve08/tess-drift)**; DR4 eclipser, 9.315 d; DR3 and VSX eclipser, 1.63 d; Green 1.82 d | Russell, BroadbandBug, Badul, Doos, Roberts, Rowen, Nilsson (all on the 9.315 d, see below); SkyDex; Kumar; Kawahara |
| TYC 1315-689-1 | 1521.7 | Green 6.11 d | Russell (census); Kumar; SkyDex; Pyo |
| TYC 8319-1664-1 | 825.6 | none found | second DPAC row (`rvs_two_body_orbit`), 818.7 +- 5.7 d, inclination 88.9 +- 1.0 deg, taken there from a preliminary astrometric orbit; DR3 orbit 825.9 d; Russell (census); Kumar; SkyDex; perhaps in Wallner's sample |
| TYC 7870-63-1 | 168.1 | DR4 long-period variable without period; DR3 and VSX 55.6 d; Green 4.83 d | Kumar |
| TYC 4313-1117-1 | 112.7 | Green 9.85 d | Hawi (inclination); Kawahara |
| TYC 2917-1206-1 | 79.32 | ATLAS 79.23 d, class dubious (Heinze et al. 2018), equal to the orbit; DR4 long-period variable without period, and 39.75 d in DPAC's class features, DR3 and VSX 39.1 d, half of it; Green 2.57 d | DR3 orbit 79.28 d; perhaps in Wallner's sample; searched by Banyal et al., not among their detections; LAMOST velocities (Qian et al. 2019; Tian et al. 2020); Hawi (inclination) |
| TYC 3664-1733-1 | 72.26 | Green 1.10 d | LAMOST type A7IV, chemically peculiar (Shang et al. 2022); among about 900,000 unvetted eclipser candidates in TESS (Kostov et al. 2025, target list); Hawi (inclination); BroadbandBug; Kawahara |
| TYC 3732-223-1 | 61.90 | DR4 long-period variable without period; Green 7.35 d | Hawi (inclination) |
| Cl Melotte 20 243 | 38.54 | **38.54 d, returning dip (Juenemann)**; DR4 19.31 d, half the orbit; Green 3.54 d | Belzedar94 (four TESS sectors tested for a brightening) |
| TYC 8698-1176-1 | 1734.6 | DR4 long-period variable, 74.7 d; ASAS and VSX 52.5 d; ASAS-SN 637 d; Green 6.63 d; Planodia 3-12 d | Acri (list of red supergiants); Russell (census) |

Zenodo numbers: Russell 25082089, census 25082077; Badul 25210453; Doos 25047082, 25327250; Roberts 25149326,
25456074; Rowen 25490817; Nilsson 25644941, 25645229; Kumar 25050256; Pyo 25699679; Hawi 25208722; Kawahara 25629275,
25643413; Acri 23927683; Planodia 25605659, 25604926. Chance (25020632) gives ten of the eleven (not TYC 6539-352-1) a
low chance of being single from the scatter of the velocities.

**How it was measured (derived here).** One trapezoid per star, with a depth for each kind of light, and one clock
through all eclipses. ASAS-SN points with the worst flags of the survey (quality & 0x617) were left out. With every
flagged point left out no date moves by more than 0.3 of its error, no main period by more than 0.7, and no depth by
more than 0.01 mag. Three tests:
- *Found without the orbit's phase.* A free search at all phases, with periods within 10 per cent of the DR4 orbit,
  finds the period of Table 1 again in all eleven. In 200 copies with shuffled light none is as good, for each star
  (data file 07). The margin is narrow for TYC 1315-689-1 (4988 against at most 4852) and small for TYC 8319-1664-1 and
  TYC 8698-1176-1. The plates alone pass clearly in most stars, but not in TYC 8331-1279-1, 1315-689-1 and 8319-1664-1.
  With period and time taken from ASAS-SN alone, the plates show the dips again in the five stars where this was tried
  (TYC 1315-689-1, 8319-1664-1, 3664-1733-1, 3732-223-1, 8698-1176-1; script not included).
- *The visible star is in front.* The DR4 epoch velocities, fitted with the period of the eclipses, put the visible
  star in front within about 2 sigma of the mid-eclipse for all eleven, for the shorter orbits to a few tenths of a
  day (data file 07b, Figure 2).
- *Old data predict new data.* With the last 700 days of ASAS-SN left out, the older data predict the eclipses of the
  nine covered stars to within 0.7 sigma (0.9 with every flagged point left out), where sigma has the same floor of 5
  per cent of the length; without it the largest difference is 1.5 sigma, and 1.9 if a second floor, 2 per cent of the
  length on the observed times, is left out as well; TYC 8319-1664-1 and TYC 8698-1176-1 had none in that time (data
  file 07c).

![Folded eclipses of eleven giants](../figures/eclipsing_giants_folded.png)

*Figure 1.* Folded light around mid-eclipse, medians per bin, with the trapezoids of Table 1. Last panel: TYC 3732-223-1
in the raw TESS light of sector 19, with the expected end of the eclipse (grey: its error). The slow drift in that panel
is not removed.

![Gaia DR4 velocities of the eleven giants on the clock of the eclipses](../figures/eclipsing_giants_velocities.png)

*Figure 2.* Gaia DR4 epoch velocities (systemic velocity taken out) on the clock of the eclipses. The visible star is in
front where the curve crosses the middle going up.

**What it could be.** An ordinary giant with a hotter normal star behind it. In ten stars the dip is deepest in blue
light (only weakly so in TYC 3732-223-1), so what disappears is hotter than what stays. For TYC 3664-1733-1, TYC
4313-1117-1, TYC 3732-223-1 and Cl Melotte 20 243 the colours alone would also fit dust, and so would the depths of
Table 1 for TYC 8331-1279-1; the fixed shape and possible shallow second dips at the other conjunction (0.01 to 0.04
mag, 0.07 mag in TYC 8331-1279-1) speak for two stars. Some cases in more detail:
- *TYC 6539-352-1.* Every 720 d the giant would hide a hot star for 47 d. The light from the ultraviolet to the
  infrared is consistent with a giant of 3900-4300 K and 150-190 solar radii and a hot star of 9,000-24,000 K, with
  about 3-9 and 4-7 solar masses, a system like zeta Aurigae. GALEX saw the ultraviolet drop to 29 per cent in a visit
  on the expected start of an eclipse. These sizes need a parallax 0.06-0.08 mas above the listed 0.263(16) mas; with
  the listed one the masses would be about twice as large.
- *TYC 8331-1279-1.* Both eclipses are seen in raw TESS light. They are consistent with a star of 7400-8200 K and 19-25
  solar radii and one of 12,000-15,000 K and 4.2-5.5 solar radii, with 4-12 and 4-7 solar masses. The shallow eclipse
  falls at BJD 2457950.23(4). Its shape is loose: 1.8 d and 0.07 mag in the table of dates, 2.4 d and 0.055 mag when the
  script was run again, both fit about as well. DR4 lists the star as an eclipser with 9.315 d. We do not see that
  period, but others have used it: Russell marks that it does not fit the orbit, BroadbandBug and Roberts read the star
  as a triple, Badul timed it, and Rowen gives it a chance of about 34 per cent. Doos took it out of a list of triples
  because TESS looked flat; the smoothed TESS light is flat, the raw light has the eclipses. rve08/tess-drift finds the
  9.315 d wrong too and reads the star as a cool giant with a hot companion; it leaves the masses open, because its own
  came out at 24 solar masses together, too many for these stars. Its period is 0.016 d longer than ours, about 9 of its
  errors, but its date for the end of 2026 agrees with ours within 0.03 d, and a second fit there gives 96.476(2) d.
- *TYC 3664-1733-1.* The LAMOST type A7IV does not look like a giant. The shape of the eclipse in TESS is consistent
  with a small giant of 7-10 solar radii that hides a little more than half of the hot star. The hot star then gives
  about 0.5 to 0.6 of the light in the green, as the spectrum asks (two codes; the mass ratio is assumed).
- *TYC 3732-223-1, possible third star (added 2026-12-31).* T. Marquart's catalogue of close pairs in the DR4 epoch
  images (arXiv:2612.32202, 19 December; doi:10.5281/zenodo.25717994, version 2 of 31 December; the star is also in version 1,
  which was public before this note and was missed by us) has a second star 77.8 +- 2.6 mas away, 1.3 mag fainter in G. That
  is far too wide for the 61.9-d orbit, so it is possibly a third star. It would give about 23 % of the G light. If the
  eclipsed pair is the brighter one, the true eclipses are about 1.3 times deeper than in Table 1 (about 4.4 times if it is
  the fainter one). The factor is for the G band; in the bands of the table it depends on the unknown colour of the second
  star. A size or temperature worked out from those depths would be off (this note gives none for this star). It may also be a
  reason for the poor fit of the DR4 orbit. The period and the dates do not
  depend on it.
- *TYC 3732-223-1.* The dip is shallow and the star varies by about 0.03 mag. The raw TESS light of sector 19 shows the
  end of an eclipse, a rise of 0.046 mag within 0.5 d at BJD 2458833.37, against 2458833.41 +- 0.16 expected. Sectors 59
  and 86 have edges of a possible dip of 0.010 mag half an orbit later (one code).
- *TYC 8698-1176-1, open.* Dips of about 0.4 mag come back at the conjunction, about equally deep in all bands (to
  about 0.1 mag), with an ingress of about 20 d. The partner is behind the giant then, and half an orbit later there
  is no dip of that size. The star also pulsates by about 0.1 mag. A hidden star of the same colour should give a
  second dip, unless the tilted, eccentric orbit misses it, and dust around a partner that is behind is not natural
  either.

The models behind the temperatures, sizes and masses are not included in the scripts; take these numbers as rough.

**How this could be wrong.** No spectrum shows the two stars apart yet. The DR4 orbits of TYC 3732-223-1 and TYC
6539-352-1 fit their data poorly (goodness of fit 7.9 and 5.9, data file 04). For TYC 6539-352-1 the file of DPAC has
a second, very broad set of velocities; it moves with the giant, so it is not the partner, and it is not used. DPAC's
own table marks this star as double-lined (`all_source_rvs`: rv_assumed_sb2 true, fraction_double_lined 0.81) and
gives no single velocity for it. DPAC's scan-angle statistic (`spurious_signal`, astro_scanangle_sig35) is above its
limit of about 3.7 for TYC 6539-352-1 (4.3), TYC 1315-689-1 (6.9) and TYC 3732-223-1 (4.4); the periods in Table 1
come from the light, not from the astrometry. DPAC's mass rows (`nss_masses`) carry its mass warning for ten of the
eleven stars; no mass is used here. A third star in the light would change depths and sizes, and
TYC 3732-223-1 possibly has one (see above); the neighbour of TYC
4313-1117-1 at 1.4 arcsec has only 1.5 per cent of the light and cannot make the dip. TYC 8319-1664-1 rests on two
well covered modern eclipses and a third with only three nights, TYC 1315-689-1 on two (the end of one was not seen),
each with one more in ASAS-3 and a few on plates. Giants pulsate, which can move the edges of the eclipses; the errors
of the dates allow for this only by the floor of 5 per cent of the length. The stars were picked because their dips
were seen, and the tests use the same public data as the search, so they are not blind.

**Not claimed.** That nobody has seen these eclipses before; the nature, temperatures or masses of the partners; that
the dips of TYC 8698-1176-1 are eclipses. The orbits are DPAC's.

**Searched.** By every name of each star we know (16 to 27 per star), 25 to 28 December 2026 (UTC):
- web search (176 queries), arXiv, NASA ADS full text, OpenAlex, Europe PMC, DataCite, and the full texts of about 370
  DR4 papers (arXiv, ADS and these papers again on 28 December, with fifteen newer papers that ADS did not hold yet);
- all DR4 tables with a source number; GAMS, OpenOrbit, WDS, ORB6, SB9, VSX; SIMBAD, names and list of papers of every
  star (mirror at Harvard, 27 December 2026; the papers are catalogues and one study of the cluster NGC 6318);
- Zenodo: the December 2026 records, with the files of those on related topics; GitHub: names in code, repositories and
  issues, and the contents of more than 6500 repositories, read again where they had changed;
- VizieR, all 20,725 catalogues within 20 arcsec of each star (mirror in South Africa, 25 to 27 December; faulty and very
  large ones at Harvard): what they hold on the light of the stars is in Table 2 and data file 08, and no row states an
  eclipse at the period of the DR4 orbit. One catalogue, a simulated sky, gave no answer.

Last read (UTC): Zenodo up to 28 December 2026, 05:55 (17,877 records new or changed since the look before; the files of
those on related topics were read until 16:52); GitHub up to 06:05, and every name in code, repositories and issues once
more that afternoon; arXiv on 28 December (newest listing: 25 December). No new record of these eclipses was found.

SIMBAD gave four more names on 27 December: Cl* NGC 6318 PCA 1609 (TYC 7870-63-1), CF 15670 (TYC 8331-1279-1), LAMOST
J000816.68+584459.2 (TYC 3664-1733-1) and AKARI-IRC-V1 J1514203-542739 (TYC 8698-1176-1). They were then asked in ADS,
arXiv and GitHub and in about 5,100 copies of repositories kept here. Only the first was met, in copies of its SIMBAD
row.

The older files were then read again for these names, on 27 and 28 December: 17,985 Zenodo files of 5,873 records and
1,342 GitHub repositories that had been read before the names were known. None of the four names is in them, apart from
the same copies of the SIMBAD row of the first (GitHub, astrobit/astro-101-materials, files of 2022; data file 08).

Not read, and other limits of this search:
- The CDS services in Strasbourg have been offline since 2026-11-30, so the notes that readers leave there could not be
  read.
- The web search ignores exact phrases and does not find even well-known objects by some kinds of name (bare Gaia
  numbers, 2MASS names), so its silence proves little. One AAVSO forum page of May 2020 that came up (node 85309)
  refuses automatic readers, and 43 other result pages could not be opened.
- GitHub: the repository derek/diplo is blocked, so it could only be read in its state of 9 December; large-file
  pointers, about 1000 repositories with unrelated names and some very large ones were not opened. Nineteen
  repositories read earlier no longer exist and could not be read again for the four names of 27 December.
- Zenodo: large files that are not about light curves were not opened, and some new records are closed. Of most records
  that have no word of astronomy only the description was searched. For the four names of 27 December, 279 older files
  in seven closed records and four files that are gone could not be read again, and about 375 members of archives,
  damaged tables and PDFs without text did not open. Of the last look, 93 files over 100 MB, 63 locked files of one
  record and three files that are gone were not read.
- Two new catalogues of eclipsing binaries, from Gaia DR4 (arXiv:2612.47379) and from TESS (arXiv:2612.47172), do not name
  any of the eleven stars in their texts. Their tables are not public yet, so the stars could not be looked up there (read
  2027-01-01).
- What appeared after the last look is not covered.

**What would test it.** The 39 eclipses of 2027 in
[predictions_2027.csv](../data/eclipsing_giants/predictions_2027.csv), fixed on 2026-12-25, with the rules in
[predictions_2027_test.txt](../data/eclipsing_giants/predictions_2027_test.txt). The earliest are 18 January (the
shallow one of TYC 8331-1279-1), 26 January (TYC 3732-223-1) and 29 January 2027 (Cl Melotte 20 243). Some dates are
close to the Sun. A blue spectrum in and one out of eclipse would show the hot star, for example TYC 6539-352-1 around
November 2027.

**Data.** Gaia DR4: Gaia Collaboration (2026), doi:10.57780/esa-da4c46f. DASCH (Harvard College Observatory); plate
dates cleaned with the lists of adowlen/dasch-haze (GitHub). ASAS-3 (Pojmanski 2002). ASAS-SN Sky Patrol (Shappee et al.
2014; Kochanek et al. 2017). TESS: QLP light curves from MAST (Huang et al. 2020). GALEX, Swift, LAMOST (catalogue
values), VSX. Heinze et al. 2018, AJ 156, 241; Green et al. 2023, MNRAS 522, 29; Shang et al. 2022, ApJS 259, 63; Qian
et al. 2019, RAA 19, 64; Tian et al. 2020, ApJS 249, 22; Kostov et al. 2025, ApJS 279, 50. The tables are in
[data/eclipsing_giants/](../data/eclipsing_giants/README.md); the scripts in
[scripts/eclipsing_giants/](../scripts/eclipsing_giants/README.md).
