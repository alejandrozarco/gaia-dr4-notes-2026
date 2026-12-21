# Independent check of the note-7 DR3-window test (Gaia DR4 3431656505612377856)

Written 2026-12-21. This is an internal working check; nothing was sent outward.

## How this check was done

- **Own code.** All code is new, in `verify/code/`. It is pure Python with no numpy, run on the mini with python3 -I, nice 19 and
  one thread. I used none of the test agent's code. I read its outputs only to compare numbers.
- **Inputs.** Copies sit in `verify/data/`:
  - the DR4 epoch XML, byte-identical to the repository file;
  - data files 01 and 03 of note 7.
- **Rule.** `../rule.txt` still has sha256 3dead5c7…a901a.
- **Queries.** I made one anonymous TAP sync query to ESA each for the DR3 row and the DR2 row of this source_id. I ran them on
  enzo under `work/verify/`. See `out/v_dr3_row.csv`, `out/v_dr2_row.csv` and `out/vquery_log.txt`.
- **Nothing else outward.** No downloads, no web searches, no other outward actions, and no processes are left running.
- **Files:**
  - parser: `vparse.py` (my own BINARY2 reader);
  - tables: `vdata.py`;
  - convention tests: `vconv.py` -> `out/vconv.txt`;
  - correlation order: `vcorr.py` -> `out/vcorr.txt`;
  - parallax-factor and scan-angle geometry: `vgeom.py` -> `out/vgeom_check.txt`;
  - simulation and break attempts: `vsim.py` -> `out/vsim.txt` and `.json`;
  - excess-noise checks: `vaen.py` -> `out/vaen.txt`;
  - run C: `vrunc.py` -> `out/vrunc.txt`.

## 1. Conventions, checked against the data

**Time.** `obs_time_tcb` is in ns from the file's TIMESYS origin, JD 2455197.5 (J2010.0, TCB).
- Transits fall between 2014.786 and 2019.780.
- `obs_time_bary_corr` is at most 360 s, and using it changes nothing to three decimals.
- The parallax factors from my own ephemeris match the file to rms 0.0015 (see below). So the times are good to well under a day.

**Along-scan model.** w = dRA\* sin(psi) + dDec cos(psi) + plx * parallax_factor_al. Fit with no orbit to all 486 used CCD observations:
- weights 1/sigma^2: parallax 7.725 +- 0.416 and pm (90.94, -99.05). This equals note 7 and the test agent's V2.
- swapping sin and cos gives pmra -99.07, which is wrong;
- flipping the sign of the parallax factor gives a parallax of -7.66.

**Parallax factor and scan angle, recomputed from scratch.**
- I used a low-precision solar ephemeris with Gaia at 1.01 times Earth's distance. The parallax factor then matches the file's
  `parallax_factor_al` over 56 transits to rms 0.0015 (largest 0.0038).
- I also assumed a nominal-scanning-law geometry: spin axis 45 deg from the Sun and perpendicular to the source. Its scan
  direction, z x u, reproduces the file's `scan_pos_angle` to rms 1.2 deg (largest 4 deg), taking the nearer of the two solutions.
- So psi is the position angle of the scan direction, east of north, and the sign of the parallax factor is as assumed above.

**Thiele-Innes orbit, the decisive test** [out/vconv.txt].
- Method: subtract the catalogue orbit from all CCD abscissae, then fit 5 parameters. Weights are 1/(sigma^2 + 0.760^2).

| orbit convention | Tp measured from | chi2 | parallax | pmra | pmdec | z vs catalogue |
|---|---|---|---|---|---|---|
| dRA\* = B X + G Y, dDec = A X + F Y | J2017.5 | **607.3** | 10.201 | 93.744 | -98.753 | -0.16, -0.25, +0.05 |
| same | J2016.0 | 9262 | 4.31 | 90.08 | -98.61 | -11.0, -9.6, +0.6 |
| same | J2010.0 | 1786 | 8.58 | 94.86 | -98.28 | -3.1, +2.6, +1.6 |
| dRA\* = A X + F Y, dDec = B X + G Y (formula quoted in the task) | J2017.5 | 1746 | 11.46 | 91.60 | -97.46 | +2.1, -5.7, +4.4 |
| minus row 1 (sign flipped) | J2017.5 | 9656 | 5.12 | 88.17 | -99.38 | -9.5, -14.4, -2.0 |

- A, B, F and G come from the standard Campbell formulae, for example A = a0 (cos w cos W - sin w sin W cos i).
- Only row 1 reproduces the catalogue:
  - all three z are within 0.25 sigma;
  - the fitted offsets are within 0.33 mas of the catalogue position relative to the file's reference point (0.32, -5.37 mas).
- Second test: a linear fit of 5 parameters plus the coefficients on X sin(psi), Y sin(psi), X cos(psi) and Y cos(psi), at the
  catalogue P, e and Tp.
  - It gives (-8.60, 2.91, -10.59, 12.80) +- about 0.5.
  - Row 1's convention expects (B, G, A, F) = (-9.24, 2.83, -10.25, 12.99).
  - The quoted formula expects (-10.25, 12.99, -9.24, 2.83).
- A scan over Tp puts the chi2 minimum 22 d from the catalogue Tp taken relative to J2017.5. The Tp error is 62 d.
- Conclusion on conventions:
  - With these A, B, F, G formulae, the data support x = A X + F Y along Dec (north) and y = B X + G Y along RA\*. This is the
    classical assignment.
  - The assignment quoted in the task ("x along RA\*") does not reproduce the catalogue.
  - t_periastron is measured from J2017.5, the DR4 reference epoch.
  - The test agent's code used the correct combination: its V1 numbers (10.201, 93.744, -98.753; 5.12 when sign-flipped) are
    identical to row 1 and row 5 here.

**Correlation-vector order** [out/vcorr.txt].
- Method: I recomputed the 12-parameter Jacobian myself and tested all 5040 orders.
- The best order is a0, omega, Omega, inc, e, P, Tp with an rms difference of 0.0146. The runner-up, at 0.0188, swaps omega and
  Tp, which correlate at r = 0.997, so the swap does not matter.
- The DR4 column order ranks 2389th (rms 0.46).
- The ten astrometric correlations are reproduced to within 0.03.
- This is the same order the test agent inferred; it is still an inference, not documentation.

**DR3 window cut.**
- Window JD 2456863.9375-2457901.86389: 26 transits in the file, of which 24 are usable (the 2014.786 and 2016.321 transits are
  empty).
- Usable data: 211 used CCD observations, 13 visibility periods (groups separated by more than 4 d), span 772.4 d.
- The nearest usable transit is 22.9 d inside the window end, so TCB, UTC or barycentric time makes no difference.
- **Comparison with DR3's own counts** (re-queried): matched_transits 26, astrometric_matched_transits 24,
  visibility_periods_used 13, astrometric_n_obs_al 208.
  - All four agree with the 24-transit sampling: 26/26, 24/24, 13/13 and 208 against 211.
  - If DR3 had also used either empty transit, it would show 25 or 26 transits and 14 or 15 visibility periods.
  - If DR3 had dropped a whole visit, it would show 12 visibility periods.

## 2. Primary recomputation (rule as written)

The primary run uses 24 transit means with equal weights, a reference epoch of J2016.0, and 400 draws from the decoded 7x7
correlation block with seed 4242. In 11 draws e < 0, handled by the equivalent orbit (-e, omega+180, Tp+P/2); the test agent
clipped such draws to e = 0.

| quantity | mine p50 (p16-p84) | agent p50 | observed | mine z | agent z | z0 (both) |
|---|---|---|---|---|---|---|
| d_parallax (mas) | -4.97 (-5.29 to -4.67) | -5.02 | -3.763 | +0.98 | +1.01 | -3.17 |
| d_pmra (mas/yr) | -4.52 (-5.18 to -3.87) | -4.45 | -7.249 | -1.87 | -1.93 | -5.55 |
| d_pmdec (mas/yr) | +8.21 (7.71 to 8.71) | +8.16 | +6.485 | -1.71 | -1.69 | +7.46 |
| AEN proxy (mas) | 8.76 (2.5-97.5 %: 8.31-9.26) | 8.78 | 6.011 | band [4.16, 18.52] | [4.15, 18.57] | |

- Verdict: **S**, with chi2 = sum z^2 = 7.41 (the agent had 7.61).
- With 4000 draws and seed 777: z = +0.99, -1.87, -1.73 and S.
- The differences from the agent's numbers are Monte Carlo noise and the different handling of e < 0.

## 3. Attempts to break the result [out/vsim.txt, out/vaen.txt]

| variant | z (parallax, pmra, pmdec) | AEN p50 | verdict |
|---|---|---|---|
| rule as written | +0.98, -1.87, -1.71 | 8.76 | S |
| 5p reference epoch J2017.5 or J2010.0 instead of J2016.0 | identical to 3 decimals | 8.76 | S |
| barycentric transit times | identical | 8.76 | S |
| CCD level, equal weights (211 obs) | +1.05, -1.74, -1.68 | 7.92 | S |
| CCD level, weights 1/sigma^2 | +1.80, -0.77, -2.46 | 6.72 | S |
| correlations ignored (independent draws) | +0.55, -0.51, -0.31 (wide) | 8.65 | S |
| full 12x12 draws: DR4 parallax/pm drawn together with the orbit, compared directly with DR3 | +1.02, -2.04, -1.81 | 8.77 | S |
| parallax bias: none / DR4 corrected / wrong sign / both corrected (DR3 zero point -0.03 assumed) | parallax z +0.98 / +0.95 / +1.02 / +0.97 | | S |
| DR3 also used both empty transits: 4 scan-angle pairs from the scanning-law geometry | max abs z 3.68 / 0.30 / 3.36 / 1.09 | 9.0-10.6 | N / S / N / S |
| one visit left out (13 cases) | as the agent's E10 (drop 2015.227: -5.47, -8.37, -7.28) | | S 8, N 3, C 2 |
| wrong conventions: quoted TI formula / Tp from J2016.0 / sign flipped | max abs z 6.7 / 19.0 / 14.6 | | C / C / C |

**The reference epoch does not matter.** In a linear 5-parameter model the two offsets absorb any change of reference epoch, so
the fitted pm and parallax do not depend on it. The test shows this directly: J2016.0, J2017.5 and J2010.0 give the same numbers.
DR3's J2016.0 and DR4's J2017.5 could matter only through perspective acceleration. No radial velocity is known; for |v_r| <=
100 km/s that term is at most about 0.06 mas/yr per year, small against denominators of 1.0-1.5. The one place an epoch matters
is t_periastron: measuring it from J2016.0 instead of J2017.5 would turn the result into C (z +19). The all-data fit rules that out.

**The parallax bias does not matter.** It does not enter the orbit term. Whichever sign is used, it moves the parallax z by at
most 0.04.

**The averaging and weighting matter somewhat, but none of the variants leaves S.** The largest change is CCD-level weighting with
1/sigma^2, which gives a pmdec z of -2.46.

**The choice of transits is better pinned down than the test agent's report says.** The agent called the verdict fragile because
DR3's transit list "cannot be checked here". The leave-one-visit-out numbers do reproduce: S 8, N 3, C 2. But DR3's own counts
(24 transits, 13 visibility periods, 208 observations) match the 24-transit sampling, and they rule out both scenarios:
- the leave-one-visit-out cases (DR3 would show 12 visibility periods);
- DR3 having used the empty transits (DR3 would show 25-26 transits and 14-15 visibility periods).

What this does not cover:
- differences inside transits, since DR3 has 3 fewer CCD observations than DR4's 211;
- DR3's own calibration and weighting.
The CCD-level variants above cover the weighting part.

**Excess noise, with an AGIS-like estimate instead of the noise-free proxy.**
- Setup: orbit draws plus Gaussian noise at the DR4 per-CCD errors, at the CCD level, solving for the excess noise that brings
  chi2 to the degrees of freedom.
- Result for the DR3 window: median 7.48 (2.5-97.5 %: 6.62-8.33). With the errors scaled by 0.85 it is 7.02 (6.18-7.92).
- DR4's own abscissae in the same window give 6.54. DR3 published 6.01.
- So the rule's proxy (8.76) runs about 15-20 % high, as the agent said. DR3's value is somewhat below even the AGIS-like
  prediction, but well inside the rule's factor-2 band.
- DR4's own data in the window, fitted with 1/sigma^2 weights, give parallax 4.190 +- 0.522 and pm (87.38, -89.13), chi2 605.
  With the excess noise in the weights: 4.83 +- 1.05, (88.72, -89.36). These match the agent's E9.
- With the catalogue orbit removed beforehand, the window data give chi2/dof 0.97, so the orbit describes DR4's own window data. This
  is expected and not independent.

## 4. Secondary runs

**Run D (DR2 window).**
- My run with the agent's 12-transit sampling reproduces its numbers: z = -0.85, +1.34, +4.20, and C through the excess-noise
  criterion. The agent had -0.83, +1.38, +4.17.
- **A point the agent missed:** the re-queried DR2 row has astrometric_matched_observations 14 and visibility_periods_used 9.
  DR4's file has 12 usable transits in 7 visibility periods in that window, plus the two empty ones. That gives 14 and 9 exactly.
  So DR2 used both transits that are empty in DR4, and run D's sampling lacks 2 of DR2's 14 transits, including the earliest one
  (2014.786).
- With scan angles for these two from the scanning-law geometry (two candidates each, parallax factors from my own ephemeris):
  - pmdec z is +3.82, +1.65, +3.65 or +2.32 (against +4.20 without them);
  - pmra z is +1.46, +0.99, +0.13 or -0.12;
  - parallax z is -0.67, -0.33, -0.03 or +0.16.
- The verdict stays C in all four cases, and only because of the excess-noise criterion.
- AGIS-like simulation for the DR2 window (DR4 per-CCD noise, 12 transits): the excess noise is 0 in 18 % of draws at the DR4
  errors and in 89 % at 0.85 times the errors. The 0.85 factor is suggested by chi2/dof 0.83 of DR4's own orbit-subtracted
  data in that window.
- DR2's published 0.0 is therefore what the catalogue orbit would give there. Run D's C does not indicate a contradiction; it
  comes from comparing a noise-free proxy with a value set by about 5 mas of per-CCD noise. The agent made the same point in E12.

**Run C (random sampling), own version.** S, with z = -0.60, -0.78, +1.99. Medians: parallax -1.53, pmra -4.67, pmdec -2.62,
AEN 9.10. The agent had S, with -1.54, -4.58, -3.41 and 8.84. The differences are within Monte Carlo noise, since the 16-84 %
ranges are about ±4.

**Run B** (orbit without 2016) was not re-checked.

## 5. Limits of this check

- DR3 and DR4 share the photons of the DR3 window, so this tests agreement with DR3's processing, not with independent data. This
  is as the rule says.
- The correlation order is inferred, not documented.
- The scan angles for the two empty transits are geometric candidates; the actual ones are unknown.
- The DR3 parallax zero point was assumed (-0.03), not computed.
- The DR3 per-CCD errors were approximated by DR4's.
- A pass does not show that the companion is dark or massive.

## Agree / disagree

- Thiele-Innes convention and Tp reference used by the test agent: **agree**. The decisive fit reproduces the catalogue only with
  the classical assignment and Tp measured from J2017.5. The formula quoted in the task (x = A X + F Y along RA\*) does not
  reproduce it.
- Time scale, scan-angle and parallax-factor definitions: **agree**.
- Validation V1 (10.201, 93.744, -98.753; 5.12 with the sign flipped) and V2 (7.725): **agree**, identical.
- Correlation order (a0, omega, Omega, inc, e, P, Tp; rms 0.015): **agree**.
- Sampling (24 transits, 211 CCD observations, 772.4 d, 13 visits): **agree**.
- Median predicted d_parallax -5.02: **agree** (mine -4.97).
- Median predicted d_pmra -4.45: **agree** (mine -4.52).
- Median predicted d_pmdec +8.16: **agree** (mine +8.21).
- AEN proxy median 8.78 (8.29-9.28): **agree** (mine 8.76, 8.31-9.26).
- z = +1.01, -1.93, -1.69: **agree** (mine +0.98, -1.87, -1.71).
- z0 = -3.17, -5.55, +7.46: **agree**, identical.
- Primary verdict S: **agree**. It also holds under every reasonable variant tried: reference epoch, time scale, CCD or transit
  level, weighting, correlations dropped or fully propagated, and the parallax-bias sign.
- "Fragile, depends on which transits DR3 used, cannot be checked": **partly disagree**. DR3's own counts (26/24 transits,
  13 visibility periods, 208 observations) match the 24-transit sampling and exclude both the leave-one-visit-out cases and the
  use of the empty transits. The leave-one-visit-out numbers themselves agree.
- Excess-noise proxy runs high: **agree** (AGIS-like median 7.5 against the proxy's 8.8).
- Run C, S: **agree**.
- Run D, C by the rule (z +4.17 for pmdec): **agree** that the number is reproduced (+4.20), and **agree** that the C rests on the
  excess-noise criterion. **Additional point:** the D sampling lacks 2 of DR2's 14 transits; with them pmdec z is 1.6-3.8, and
  DR2's AEN of 0.0 is consistent with the orbit. Run D does not weigh against the orbit.
- Run B: not re-checked.

In short: I reproduce the test agent's numbers and its primary verdict, S (consistent). The result is less fragile than the agent
said, because DR3's own counts match the sampling. Run D's C rests on the excess-noise rule and on a sampling that lacks two of
DR2's transits.
